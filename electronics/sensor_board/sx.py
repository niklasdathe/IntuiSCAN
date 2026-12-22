"""Minimal S-expression reader and writer for KiCad files."""
import re

_TOK = re.compile(r'"((?:[^"\\]|\\.)*)"|([()])|([^\s()"]+)')


class Q(str):
    """A quoted string."""


def load(text):
    stack = [[]]
    for m in _TOK.finditer(text):
        if m.group(2) == "(":
            stack.append([])
        elif m.group(2) == ")":
            x = stack.pop()
            stack[-1].append(x)
        elif m.group(3) is not None:
            stack[-1].append(m.group(3))
        else:
            stack[-1].append(Q(m.group(1)))
    return stack[0][0]


def dump(x, ind=0):
    if isinstance(x, Q):
        return f'"{x}"'
    if not isinstance(x, list):
        return str(x)
    if not any(isinstance(y, list) for y in x):
        return "(" + " ".join(dump(y) for y in x) + ")"
    pad = "\n" + "\t" * (ind + 1)
    s = "("
    for i, y in enumerate(x):
        s += (pad if isinstance(y, list) else (" " if i else "")) + dump(y, ind + 1)
    return s + "\n" + "\t" * ind + ")"


def find(x, key):
    return [y for y in x if isinstance(y, list) and y and y[0] == key]
