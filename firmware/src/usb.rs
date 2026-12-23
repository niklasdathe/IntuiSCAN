//! USB serial port (CDC-ACM). Only the USB interrupt touches the USB controller; the main loop
//! hands it finished packets through a queue and receives commands from it.

use core::cell::{RefCell, UnsafeCell};
use core::sync::atomic::{AtomicBool, AtomicUsize, Ordering};
use cortex_m::interrupt::{free, Mutex};
use cortex_m::peripheral::NVIC;
use hal::gpio::{Input, Pin, Pull};
use hal::otg_fs::{UsbBus, UsbBusType, USB};
use hal::pac::{interrupt, Interrupt};
use intuiscan_wire::packet::{
    COMMAND_LEN, COMMAND_MAGIC, CRC_LEN, FRAME_LEN, HEADER_LEN, STATUS_LEN,
};
use intuiscan_wire::Command;
use stm32f4xx_hal as hal;
use usb_device::prelude::*;
use usbd_serial::{CdcAcmClass, USB_CLASS_CDC};

/// Full-speed bulk packets.
const PACKET: usize = 64;
// The last USB packet of every packet is a short one, which makes the PC hand it on at once.
const _: () = assert!(
    !FRAME_LEN.is_multiple_of(PACKET)
        && !(HEADER_LEN + STATUS_LEN + CRC_LEN).is_multiple_of(PACKET)
);

/// Packets waiting for USB. Written by the main loop at HEAD, sent by the interrupt from TAIL.
const SLOTS: usize = 4;
struct Queue {
    data: [UnsafeCell<[u8; FRAME_LEN]>; SLOTS],
    len: [AtomicUsize; SLOTS],
    head: AtomicUsize,
    tail: AtomicUsize,
}
// SAFETY: a slot belongs to the main loop until HEAD moves past it, then to the interrupt until
// TAIL moves past it.
unsafe impl Sync for Queue {}
static QUEUE: Queue = Queue {
    data: [const { UnsafeCell::new([0; FRAME_LEN]) }; SLOTS],
    len: [const { AtomicUsize::new(0) }; SLOTS],
    head: AtomicUsize::new(0),
    tail: AtomicUsize::new(0),
};

static FLUSH: AtomicBool = AtomicBool::new(false);
static HOST_LEFT: AtomicBool = AtomicBool::new(false);
/// `Some(None)`: a command arrived damaged.
static COMMAND: Mutex<RefCell<Option<Option<Command>>>> = Mutex::new(RefCell::new(None));

/// Let `fill` write a packet into a free slot and queue it. False when no slot was free or
/// `fill` gave up.
pub fn with_slot(fill: impl FnOnce(&mut [u8; FRAME_LEN]) -> Option<usize>) -> bool {
    let head = QUEUE.head.load(Ordering::Relaxed);
    // One slot stays empty, so that head == tail means an empty queue.
    let next = (head + 1) % SLOTS;
    if next == QUEUE.tail.load(Ordering::Acquire) {
        return false;
    }
    // SAFETY: the slot at HEAD is free, see `Queue`.
    let Some(n) = fill(unsafe { &mut *QUEUE.data[head].get() }) else {
        return false;
    };
    QUEUE.len[head].store(n, Ordering::Relaxed);
    QUEUE.head.store(next, Ordering::Release);
    NVIC::pend(Interrupt::OTG_FS);
    true
}

/// Throw away the packets that wait. The interrupt does it before this returns, so the main loop
/// does not see HEAD move.
pub fn flush() {
    FLUSH.store(true, Ordering::Release);
    NVIC::pend(Interrupt::OTG_FS);
    cortex_m::asm::dsb();
    cortex_m::asm::isb();
}

pub fn take_command() -> Option<Option<Command>> {
    free(|cs| COMMAND.borrow(cs).borrow_mut().take())
}

/// True once after the PC closed the port, went to sleep or was unplugged. The caller flushes.
pub fn host_left() -> bool {
    HOST_LEFT.swap(false, Ordering::Relaxed)
}

struct Port {
    device: UsbDevice<'static, UsbBusType>,
    serial: CdcAcmClass<'static, UsbBusType>,
    /// Bytes of the packet at TAIL that were sent.
    sent: usize,
    command: [u8; COMMAND_LEN],
    got: usize,
    connected: bool,
}

static PORT: Mutex<RefCell<Option<Port>>> = Mutex::new(RefCell::new(None));

pub fn start(usb: USB) {
    static mut MEMORY: [u32; 128] = [0; 128];
    static mut BUS: Option<usb_device::bus::UsbBusAllocator<UsbBusType>> = None;
    // SAFETY: called once, from main, before the USB interrupt is enabled.
    let bus = unsafe {
        {
            let (bus, memory) = (&raw mut BUS, &raw mut MEMORY);
            (*bus).insert(UsbBus::new(usb, &mut *memory))
        }
    };
    let serial = CdcAcmClass::new(bus, PACKET as u16);
    // pid.codes test identity: allowed for our own bench only, a product needs its own.
    let device = UsbDeviceBuilder::new(bus, UsbVidPid(0x1209, 0x0001))
        .device_class(USB_CLASS_CDC)
        .strings(&[StringDescriptors::default()
            .manufacturer("Intui")
            .product("IntuiSCAN scanner")])
        .unwrap()
        .self_powered(true)
        .build();
    free(|cs| {
        PORT.borrow(cs).replace(Some(Port {
            device,
            serial,
            sent: 0,
            command: [0; COMMAND_LEN],
            got: 0,
            connected: false,
        }))
    });
    // SAFETY: everything the interrupt uses is in place.
    unsafe { NVIC::unmask(Interrupt::OTG_FS) };
}

#[interrupt]
fn OTG_FS() {
    static mut MINE: Option<Port> = None;
    // Take the port out of the shared cell once; from then on it lives here.
    if MINE.is_none() {
        *MINE = free(|cs| PORT.borrow(cs).take());
    }
    if let Some(p) = MINE {
        p.run();
    }
}

impl Port {
    fn run(&mut self) {
        self.device.poll(&mut [&mut self.serial]);

        let connected = self.device.state() == UsbDeviceState::Configured && self.serial.dtr();
        if self.connected && !connected {
            HOST_LEFT.store(true, Ordering::Relaxed);
            self.got = 0;
        }
        self.connected = connected;

        let mut buf = [0; PACKET];
        while let Ok(n) = self.serial.read_packet(&mut buf) {
            for &b in &buf[..n] {
                self.receive(b);
            }
        }
        if FLUSH.swap(false, Ordering::Acquire) {
            // The PC gets the rest of a packet it has begun to read: cut short, the packet would
            // swallow the answer that follows.
            let tail = QUEUE.tail.load(Ordering::Relaxed);
            let keep = usize::from(self.sent > 0 && connected);
            if keep == 0 {
                self.sent = 0;
            }
            QUEUE.head.store((tail + keep) % SLOTS, Ordering::Release);
        }
        while self.send() {}
    }

    /// Collect a command; anything else on the line (a modem program's "AT") is skipped.
    fn receive(&mut self, b: u8) {
        if self.got < COMMAND_MAGIC.len() && b != COMMAND_MAGIC[self.got] {
            self.got = 0;
            if b != COMMAND_MAGIC[0] {
                return;
            }
        }
        self.command[self.got] = b;
        self.got += 1;
        if self.got == COMMAND_LEN {
            self.got = 0;
            let c = Command::decode(&self.command);
            free(|cs| COMMAND.borrow(cs).replace(Some(c)));
        }
    }

    /// Hand the next 64 bytes to the USB controller; false when it is busy or nothing waits.
    fn send(&mut self) -> bool {
        let tail = QUEUE.tail.load(Ordering::Relaxed);
        if !self.connected || tail == QUEUE.head.load(Ordering::Acquire) {
            return false;
        }
        let len = QUEUE.len[tail].load(Ordering::Relaxed);
        // SAFETY: the slot at TAIL belongs to this interrupt, see `Queue`.
        let data = unsafe { &*QUEUE.data[tail].get() };
        let end = (self.sent + PACKET).min(len);
        let Ok(n) = self.serial.write_packet(&data[self.sent..end]) else {
            return false;
        };
        self.sent += n;
        if self.sent == len {
            self.sent = 0;
            QUEUE.tail.store((tail + 1) % SLOTS, Ordering::Release);
        }
        true
    }
}

/// PB12, 3/5 of the USB plug's 5 V on the carrier board and open on a bare module.
pub struct VbusPin(Pin<'B', 12, Input>);

impl VbusPin {
    pub fn new(pin: Pin<'B', 12, Input>) -> Self {
        VbusPin(pin)
    }

    /// Is a computer there? With the pull-down only a real voltage reads high. An open pin follows
    /// the pull-up as well: a bare module, which has no other supply than USB. Without a computer
    /// the board's 15 kΩ to ground win against the pull-up (30 to 50 kΩ, F401 datasheet).
    pub fn present(&mut self) -> bool {
        self.with(Pull::Down) || self.with(Pull::Up)
    }

    fn with(&mut self, pull: Pull) -> bool {
        self.0.set_internal_resistor(pull);
        cortex_m::asm::delay(840); // 10 µs
        self.0.is_high()
    }
}
