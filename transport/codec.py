"""CPU reference for three distinct ways of transporting the SAME linear outputs.

No new measurements. Each message is one row of 16 four-bit integers.
"""
import numpy as np

D, S, Q = 16, 32, 1 << 26
SCHEMES = ("interval", "image", "joint")


def digits(x):
    x = np.asarray(x)
    if x.ndim != 2 or x.shape[1] != D or x.dtype.kind not in "iu" or np.any(x < 0) or np.any(x >= 16):
        raise ValueError("Expected a matrix of 16 four-bit integers per row")
    return x.astype(np.uint32, copy=False)


def pack(fields, widths):
    a = np.asarray(fields)
    if a.dtype.kind not in "iu" or a.ndim != 2 or a.shape[1] != len(widths):
        raise ValueError("One integer field per width is required")
    out = np.zeros((len(a), (sum(widths)+31)//32), dtype=np.uint32)
    pos = 0
    for j, width in enumerate(widths):
        if not 1 <= width <= 31 or np.any(a[:, j] < 0) or np.any(a[:, j] >= 1 << width):
            raise ValueError("Field value out of range")
        word, bit = divmod(pos, 32)
        v = a[:, j].astype(np.uint32, copy=False)
        out[:, word] |= v << bit
        if bit+width > 32:
            out[:, word+1] |= v >> (32-bit)
        pos += width
    return out


def unpack(words, widths):
    a = np.asarray(words)
    if a.dtype != np.uint32 or a.ndim != 2 or a.shape[1] != (sum(widths)+31)//32:
        raise ValueError("Invalid message length or type")
    if sum(widths) % 32 and np.any(a[:, -1] >> (sum(widths) % 32)):
        raise ValueError("Noncanonical padding")
    out = np.empty((len(a), len(widths)), np.uint32)
    pos = 0
    for j, width in enumerate(widths):
        if not 1 <= width <= 31:
            raise ValueError("Invalid bit width")
        word, bit = divmod(pos, 32)
        v = a[:, word] >> bit
        if bit+width > 32:
            v |= a[:, word+1] << (32-bit)
        out[:, j] = v & ((1 << width)-1)
        pos += width
    return out


class Chain:
    """An integer rank factorization with zero, one or two seven-symbol blocks."""

    def __init__(self, drops):
        if type(drops) is not int or drops not in (0, 1, 2):
            raise ValueError("drops must be 0, 1, or 2")
        self.h = drops
        self.r = D-drops
        self.pairs = 6*drops
        self.V = np.zeros((self.r, D), dtype=np.int64)
        self.U = np.zeros((D, self.r), dtype=np.int64)
        for t in range(drops):
            i, j = 7*t, 6*t
            for k in range(6):
                self.V[j+k, i+k:i+k+2] = S, 1
                self.U[i+k, j+k] = 1
                self.U[i+6, j+k] = (-1)**(k+1)*S**(6-k)
        for i in range(7*drops, D):
            self.V[i-drops, i] = 1
            self.U[i, i-drops] = S
        self.U.flags.writeable = self.V.flags.writeable = False

    def widths(self, scheme):
        if scheme not in SCHEMES:
            raise ValueError(scheme)
        if scheme == "joint":
            return [4]*D
        return ([8 if scheme == "image" else 9]*self.pairs + [4]*(self.r-self.pairs))

    def project(self, x):
        return digits(x) @ self.V.T.astype(np.uint32)

    def recover_inputs(self, values):
        """Rebuild each digit from the encoded channels and check overlaps."""
        a = np.asarray(values)
        if a.dtype != np.uint32 or a.ndim != 2 or a.shape[1] != self.r:
            raise ValueError("Expected one uint32 per channel")
        if np.any(a[:, :self.pairs] > 495) or np.any(a[:, :self.pairs] & 16) or np.any(a[:, self.pairs:] > 15):
            raise ValueError("Outside the channel alphabets")
        x = np.empty((len(a), D), np.uint32)
        for t in range(self.h):
            cols = a[:, 6*t:6*t+6]
            x[:, 7*t:7*t+6] = cols >> 5
            x[:, 7*t+6] = cols[:, -1] & 15
            if np.any((cols[:, :-1] & 15) != (cols[:, 1:] >> 5)):
                raise ValueError("Inconsistent copies of an input digit")
        x[:, 7*self.h:] = a[:, self.pairs:]
        return x

    def encode_channels(self, values, scheme):
        widths = self.widths(scheme)
        x = self.recover_inputs(values)
        if scheme == "joint":
            return pack(x, widths)
        if scheme == "image":
            a = values.copy()
            c = a[:, :self.pairs]
            c[:] = ((c >> 5) << 4) | (c & 15)
            return pack(a, widths)
        return pack(values, widths)

    def decode_channels(self, words, scheme):
        a = unpack(words, self.widths(scheme))
        if scheme == "joint":
            return self.project(a)
        if scheme == "image":
            c = a[:, :self.pairs]
            c[:] = ((c >> 4) << 5) | (c & 15)
        self.recover_inputs(a)
        return a

    def encode(self, x, scheme="image"):
        return self.encode_channels(self.project(x), scheme)

    def decode(self, words, scheme="image"):
        values = self.decode_channels(words, scheme)
        # The uint32 low bits are enough since S*Q=2^31 divides 2^32.
        result = values @ self.U.T.astype(np.uint32)
        return ((result+16) >> 5) & (Q-1)
