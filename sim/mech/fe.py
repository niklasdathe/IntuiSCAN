"""Linear-elastic finite elements on a voxel grid (trilinear 8-node hexahedra).

Our own small solver for the stiffness study of the TLS-2 head (issue #76): every voxel is a
cube of side h, so one element stiffness matrix serves the whole mesh and the assembly is a
few index arrays. Statics by conjugate gradients (algebraic multigrid preconditioner when
pyamg is installed, Jacobi otherwise); the first modes by shift-invert Lanczos.

Element: isotropic hex8 with 2 x 2 x 2 Gauss integration (Zienkiewicz & Taylor, The Finite
Element Method, vol. 1, 7th ed., ch. 6). Full integration is stiff in bending when a wall is
only a few elements thick (shear locking); the beam tests in sim/mech/tests/test_fe.py measure
that error against Euler-Bernoulli and Timoshenko results, and the study reports it.

Units: mm, N, MPa (N/mm^2), tonne/mm^3 for density (so forces in N, frequencies in Hz).
"""
from __future__ import annotations

import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as spla

# corner order: (i, j, k) bits -> node (x, y, z) offsets
CORNERS = np.array([[0, 0, 0], [1, 0, 0], [1, 1, 0], [0, 1, 0],
                    [0, 0, 1], [1, 0, 1], [1, 1, 1], [0, 1, 1]], float)


def hex8_stiffness(h, E, nu):
    """24 x 24 stiffness matrix of a cube of side h (2x2x2 Gauss)."""
    lam = E * nu / ((1 + nu) * (1 - 2 * nu))
    mu = E / (2 * (1 + nu))
    D = np.zeros((6, 6))
    D[:3, :3] = lam
    D[np.arange(3), np.arange(3)] += 2 * mu
    D[3:, 3:] = np.eye(3) * mu
    s = np.array([-1, 1]) / np.sqrt(3.0)
    xi = CORNERS * 2 - 1                       # natural corner coordinates
    K = np.zeros((24, 24))
    J = h / 2.0                                # dx/dxi for a cube
    for a in s:
        for b in s:
            for c in s:
                p = np.array([a, b, c])
                dN = np.zeros((8, 3))
                for n in range(8):
                    f = 1 + xi[n] * p
                    dN[n, 0] = xi[n, 0] * f[1] * f[2] / 8
                    dN[n, 1] = xi[n, 1] * f[0] * f[2] / 8
                    dN[n, 2] = xi[n, 2] * f[0] * f[1] / 8
                dN /= J
                B = np.zeros((6, 24))
                for n in range(8):
                    gx, gy, gz = dN[n]
                    B[0, 3 * n] = gx
                    B[1, 3 * n + 1] = gy
                    B[2, 3 * n + 2] = gz
                    B[3, 3 * n] = gy
                    B[3, 3 * n + 1] = gx
                    B[4, 3 * n + 1] = gz
                    B[4, 3 * n + 2] = gy
                    B[5, 3 * n] = gz
                    B[5, 3 * n + 2] = gx
                K += B.T @ D @ B * J ** 3      # weight 1 per Gauss point
    return K


class VoxelModel:
    """occ: bool array (nx, ny, nz) of solid voxels; origin: world position of voxel (0,0,0)'s
    low corner; h: voxel side (mm)."""

    def __init__(self, occ, origin, h, E=70000.0, nu=0.33, rho=2.70e-9):
        self.occ = np.asarray(occ, bool)
        self.origin = np.asarray(origin, float)
        self.h, self.E, self.nu, self.rho = float(h), E, nu, rho
        nx, ny, nz = self.occ.shape
        ei = np.argwhere(self.occ)                                  # element (i, j, k)
        corner = (ei[:, None, :] + CORNERS[None].astype(int))       # (ne, 8, 3)
        gid = corner[..., 0] * (ny + 1) * (nz + 1) + corner[..., 1] * (nz + 1) + corner[..., 2]
        used, inv = np.unique(gid, return_inverse=True)
        self.conn = inv.reshape(gid.shape)                          # (ne, 8) compact node ids
        self.nn = len(used)
        ijk = np.stack([used // ((ny + 1) * (nz + 1)), (used // (nz + 1)) % (ny + 1), used % (nz + 1)], 1)
        self.nodes = self.origin + ijk * self.h                     # (nn, 3)
        self.elem_ijk = ei
        self.centres = self.origin + (ei + 0.5) * self.h
        self.Ke = hex8_stiffness(self.h, E, nu)
        self._K = None
        self.point_mass = np.zeros(self.nn)

    # -- assembly ----------------------------------------------------------------------
    def dofs(self):
        return (self.conn[:, :, None] * 3 + np.arange(3)[None, None]).reshape(len(self.conn), 24)

    def K(self):
        if self._K is None:
            d = self.dofs()
            rows = np.repeat(d, 24, axis=1).ravel()
            cols = np.tile(d, (1, 24)).ravel()
            vals = np.tile(self.Ke.ravel(), len(d))
            self._K = sp.csr_matrix((vals, (rows, cols)), shape=(3 * self.nn, 3 * self.nn))
        return self._K

    def nodal_mass(self):
        """Lumped mass per node (t): voxel mass shared by its 8 corners, plus point masses."""
        m = np.zeros(self.nn)
        np.add.at(m, self.conn.ravel(), self.rho * self.h ** 3 / 8.0)
        return m + self.point_mass

    def add_mass(self, mass_t, centre, radius):
        """Spread a lumped mass (an optic, a carrier, a board) over the nodes within radius."""
        d = np.linalg.norm(self.nodes - np.asarray(centre, float), axis=1)
        sel = np.where(d <= radius)[0]
        if len(sel) == 0:
            sel = np.array([int(np.argmin(d))])
        self.point_mass[sel] += mass_t / len(sel)
        return sel

    def nodes_in_box(self, lo, hi):
        lo, hi = np.asarray(lo, float), np.asarray(hi, float)
        return np.where(np.all((self.nodes >= lo - 1e-9) & (self.nodes <= hi + 1e-9), axis=1))[0]

    # -- solves ------------------------------------------------------------------------
    def _free(self, fixed_nodes):
        fixed = np.zeros(3 * self.nn, bool)
        fixed[(np.asarray(fixed_nodes)[:, None] * 3 + np.arange(3)).ravel()] = True
        return np.where(~fixed)[0]

    def solve(self, F, fixed_nodes, tol=1e-9):
        """Displacements (nn, 3) for nodal forces F (nn, 3) with fixed_nodes clamped."""
        free = self._free(fixed_nodes)
        Kf = self.K()[free][:, free].tocsr()
        b = np.asarray(F, float).ravel()[free]
        M = None
        try:
            import pyamg
            # rigid-body modes as the near-null space (elasticity), restricted to the free dofs
            c = self.nodes - self.nodes.mean(0)
            Bf = np.zeros((self.nn, 3, 6))
            for i in range(3):
                Bf[:, i, i] = 1.0
            Bf[:, 1, 3], Bf[:, 2, 3] = -c[:, 2], c[:, 1]
            Bf[:, 0, 4], Bf[:, 2, 4] = c[:, 2], -c[:, 0]
            Bf[:, 0, 5], Bf[:, 1, 5] = -c[:, 1], c[:, 0]
            Bm = Bf.reshape(3 * self.nn, 6)[free]
            ml = pyamg.smoothed_aggregation_solver(Kf, B=Bm, max_coarse=500)
            M = ml.aspreconditioner()
        except ImportError:
            M = sp.diags(1.0 / Kf.diagonal())
        x, info = spla.cg(Kf, b, rtol=tol, maxiter=5000, M=M)
        if info != 0:
            raise RuntimeError(f"CG did not converge (info {info})")
        u = np.zeros(3 * self.nn)
        u[free] = x
        return u.reshape(-1, 3)

    def body_force(self, acc):
        """Nodal forces (N) for a uniform acceleration field acc (mm/s^2) acting on all mass
        (d'Alembert: the load is -m a; pass the gravity vector itself for weight)."""
        return self.nodal_mass()[:, None] * np.asarray(acc, float)[None]

    def modes(self, fixed_nodes, k=3):
        """First k natural frequencies (Hz) and mode shapes (nn, 3, k)."""
        free = self._free(fixed_nodes)
        Kf = self.K()[free][:, free].tocsc()
        m = np.repeat(self.nodal_mass(), 3)[free]
        Mf = sp.diags(m)
        w2, v = spla.eigsh(Kf, k=k, M=Mf, sigma=0.0, which="LM")
        o = np.argsort(w2)
        f = np.sqrt(np.maximum(w2[o], 0)) / (2 * np.pi)
        V = np.zeros((3 * self.nn, k))
        V[free] = v[:, o]
        return f, V.reshape(self.nn, 3, k)


def rigid_fit(points, disp):
    """Least-squares rigid motion of a node set: translation t at the set's centroid and small
    rotation vector w (rad), disp ~ t + w x (p - c). Returns (c, t, w)."""
    P = np.asarray(points, float)
    U = np.asarray(disp, float)
    c = P.mean(0)
    r = P - c
    A = np.zeros((3 * len(P), 6))
    for i, (x, y, z) in enumerate(r):
        A[3 * i:3 * i + 3, :3] = np.eye(3)
        A[3 * i:3 * i + 3, 3:] = np.array([[0, z, -y], [-z, 0, x], [y, -x, 0]])
    sol, *_ = np.linalg.lstsq(A, U.ravel(), rcond=None)
    return c, sol[:3], sol[3:]
