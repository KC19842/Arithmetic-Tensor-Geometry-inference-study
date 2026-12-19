"""Two-round CPU simulation of two independent shared 16-symbol labels."""
import numpy as np

Q = 1 << 26
METHODS = ("raw", "packed", "linear", "entropy", "lookup",
           "dense", "factor", "stream", "positional")
PLACES = ("A", "B")
PANELS = ("uniform", "skew")
# Receiver-local functions. Both preserve the source frequencies in each panel.
F = np.array([0,1,8,6,10,15,12,5,11,4,9,2,14,7,13,3], np.uint8)
G = np.array([0,1,6,10,2,13,9,11,4,5,14,8,12,7,3,15], np.uint8)


def inputs(panel, n, seed):
    assert panel in PANELS and n % 8192 == 0
    counts = [1] * 16 if panel == "uniform" else [16, 2] + [1] * 14
    values = np.repeat(np.arange(16, dtype=np.uint8), counts)
    base = np.column_stack((np.repeat(values, len(values)), np.tile(values, len(values))))
    rows = np.tile(base, (n // len(base), 1))
    np.random.default_rng(seed).shuffle(rows)
    return rows[:,0].copy(), rows[:,1].copy()


def words(a, b):
    return (a << 4) | b


def halves(x):
    return x >> 4, x & 15


def nibbles(x):
    return words(x[0::2], x[1::2])


def unpair(x):
    y = np.empty(2 * len(x), dtype=np.uint8)
    y[0::2], y[1::2] = halves(x)
    return y


def linear(x):
    # Upper triangular binary map, its own inverse on four-bit words.
    return x ^ (x >> 2)


def prefix(x):
    """Layered prefix code with lengths 1, 4, 5 for 0, 1 and each other value."""
    active = x != 0
    v = x[active]
    h = v >> 1
    bits = np.concatenate((active, (h >> 2) & 1, (h >> 1) & 1,
                           h & 1, v[h != 0] & 1))
    assert len(bits) % 8 == 0
    return np.packbits(bits)


def unprefix(packet, n):
    bits = np.unpackbits(packet)
    active = bits[:n].astype(bool)
    m = int(np.count_nonzero(active))
    h = (bits[n:n+m] << 2) | (bits[n+m:n+2*m] << 1) | bits[n+2*m:n+3*m]
    v = np.ones(m, dtype=np.uint8)
    use = h != 0
    v[use] = (h[use] << 1) | bits[n+3*m:]
    y = np.zeros(n, dtype=np.uint8)
    y[active] = v
    return y


def direct_tables(mode):
    """Numerator rows at denominator Q, or their eight rank-one weights."""
    if mode == "dense":
        table = np.zeros((16,16), np.uint64)
        for i in range(0,16,2):
            table[i:i+2,i:i+2] = ((Q,Q*Q),(1,Q))
    else:
        table = np.zeros((16,8), np.uint32)
        for i in range(0,16,2):
            table[i:i+2,i//2] = (Q,1)
    return table


def finish(numer):
    # The exact scaled numerator plus Q/2 fits below 2^60.
    return (((numer + Q//2) >> 26) & (Q-1)).astype(np.uint8)


def pairs(g, shift, dtype):
    return g[0::2].astype(dtype) | (g[1::2].astype(dtype) << shift)


def build(mode, place, panel, f=F, g=G):
    """Return one batch function. Packet copies emulate directed sends."""
    if mode not in METHODS or place not in PLACES or panel not in PANELS:
        raise ValueError((mode, place, panel))
    assert f.shape == g.shape == (16,) and f.dtype == g.dtype == np.uint8
    assert max(f.max(), g.max()) < 16
    together = place == "A"
    if mode in ("dense", "factor"):
        source = direct_tables(mode)
        target = (g.astype(np.uint64) if mode == "dense" else
                  pairs(g,26,np.uint64))

        def contract(a, b):
            px = a.copy() if together else nibbles(a).copy()
            py = source[b].copy()
            i = px if together else unpair(px)
            if mode == "dense":
                j = (py == Q).argmax(axis=1).astype(np.uint8)
            else:
                k = py.argmax(axis=1)
                bit = py[np.arange(len(k)),k] == 1
                j = ((k << 1) | bit).astype(np.uint8)
            u, v = f[i], py @ target
            if together:
                y = finish(u*v).copy()
            else:
                u = unpair(nibbles(u).copy())
                y = finish(u*v.copy())
            return i,j,y
        return contract

    if mode == "raw":
        def direct(a, b):
            i,j = a.copy(),b.copy()
            if together:
                y = (f[i]*g[j]).copy()
            else:
                y = f[i].copy()*g[j].copy()
            return i,j,y
        return direct

    if mode == "entropy" and panel == "skew":
        def entropy(a, b):
            n = len(a)
            if together:
                # A single codeword for the block of pairs. No side information.
                i,j = np.split(unprefix(prefix(np.concatenate((a,b))).copy(),2*n),2)
                y = (f[i]*g[j]).copy()
            else:
                i = unprefix(prefix(a).copy(),n)
                j = unprefix(prefix(b).copy(),n)
                y = (unprefix(prefix(f[i]).copy(),n) *
                     unprefix(prefix(g[j]).copy(),n))
            return i,j,y
        return entropy

    if mode in ("stream","positional"):
        shift,dtype = (26,np.uint64) if mode == "stream" else (8,np.uint16)
        local = pairs(g,shift,dtype) if together else pairs(g,4,np.uint8)

        def streamed(a,b):
            if together:
                i,j = halves(words(a,b).copy())
                x,v = f[i],local[j >> 1]
                p = j & 1
            else:
                i,j = unpair(nibbles(a).copy()),unpair(nibbles(b).copy())
                x = unpair(nibbles(f[i]).copy())
                # Return both counterfactual table values in a byte.
                z = local[j >> 1].copy()
                v = (z & 15).astype(dtype) | ((z >> 4).astype(dtype) << shift)
                p = b & 1
            # For stream this implements exact round-and-reduce on the valid
            # domain. The low product is <=225, well below Q/2.
            y = ((x*v) >> (p*shift)).astype(np.uint8)
            return i,j,y.copy() if together else y
        return streamed

    if mode == "lookup" and together:
        lut = (f[:,None]*g[None,:]).reshape(-1)

        def lookup(a,b):
            x = words(a,b).copy()
            i,j = halves(x)
            return i,j,lut[x].copy()
        return lookup

    # The uniform entropy code and the identity binary network code
    # coincide with ordinary packing. B lacks a colocated joint lookup.
    def packed(a,b):
        if mode == "linear":
            a,b = linear(a),linear(b)
        if together:
            i,j = halves(words(a,b).copy())
        else:
            i,j = unpair(nibbles(a).copy()),unpair(nibbles(b).copy())
        if mode == "linear":
            i,j = linear(i),linear(j)
        if together:
            y = (f[i]*g[j]).copy()
        else:
            y = unpair(nibbles(f[i]).copy()) * unpair(nibbles(g[j]).copy())
        return i,j,y
    return packed
