"""Optimal 15-puzzle solver.

Method: disjoint additive pattern databases. Two partitions of the tiles
(5+5+5 and 4+4+4+3) each give an admissible heuristic: for every group, a
precomputed table holds the fewest moves of that group's tiles needed to
bring them home, with the blank tracked and moves of other tiles free.
The heuristic is the max of the two partition sums.

Search: a weighted A* (weight 1.15) first finds a solution, giving an
upper bound. A depth-first branch-and-bound then proves no solution
shorter than that bound exists (checking bound-2, since solution length
parity is fixed by the blank's colour); if it finds a shorter solution
the proof repeats. The reported number is therefore the proven optimum.

Tables ship in tables.txt: the seven pattern tables concatenated,
lzma-compressed and base85-encoded as text. They are unpacked once.
"""

import base64
import heapq
import lzma
import os
import sys

# Neighbours of each cell.
ADJ = []
for _i in range(16):
    _r, _c = divmod(_i, 4)
    _ns = []
    if _r > 0:
        _ns.append(_i - 4)
    if _r < 3:
        _ns.append(_i + 4)
    if _c > 0:
        _ns.append(_i - 1)
    if _c < 3:
        _ns.append(_i + 1)
    ADJ.append(tuple(_ns))

# Partition B: three groups of five tiles. Partition F: 4+4+4+3.
BGROUPS = [(1, 2, 3, 4, 8), (5, 6, 7, 11, 12), (9, 10, 13, 14, 15)]
FGROUPS = [(1, 2, 5, 6), (3, 4, 7, 8), (9, 10, 13, 14), (11, 12, 15)]
BTILE_G = [0] * 16
BTILE_I = [0] * 16
for _gi, _g in enumerate(BGROUPS):
    for _idx, _t in enumerate(_g):
        BTILE_G[_t] = _gi
        BTILE_I[_t] = _idx
FTILE_G = [0] * 16
FTILE_I = [0] * 16
for _gi, _g in enumerate(FGROUPS):
    for _idx, _t in enumerate(_g):
        FTILE_G[_t] = _gi
        FTILE_I[_t] = _idx

BIT = [1 << i for i in range(16)]
MASK = [(1 << i) - 1 for i in range(16)]


def _load_tables():
    bot = os.environ.get("MAKEFUN_BOT_DIR") or os.path.dirname(
        os.path.abspath(__file__))
    with open(os.path.join(bot, "tables.txt"), "rb") as fh:
        raw = lzma.decompress(base64.b85decode(b"".join(fh.read().split())))
    sizes = [5765760, 5765760, 5765760, 524160, 524160, 524160, 43680]
    tables = []
    off = 0
    for size in sizes:
        tables.append(raw[off:off + size])
        off += size
    return tables[:3], tables[3:]


BTABLES, FTABLES = _load_tables()
BCACHE = [{}, {}, {}]
FCACHE = [{}, {}, {}, {}]


def rank6(p0, p1, p2, p3, p4, p5):
    """Rank of 6 distinct cells among 16 (Lehmer code, P(16,6) states)."""
    used = BIT[p0]
    r = p0 * 360360
    r += (p1 - (used & MASK[p1]).bit_count()) * 24024
    used |= BIT[p1]
    r += (p2 - (used & MASK[p2]).bit_count()) * 1716
    used |= BIT[p2]
    r += (p3 - (used & MASK[p3]).bit_count()) * 132
    used |= BIT[p3]
    r += (p4 - (used & MASK[p4]).bit_count()) * 11
    used |= BIT[p4]
    return r + (p5 - (used & MASK[p5]).bit_count())


def rank5(p0, p1, p2, p3, p4):
    used = BIT[p0]
    r = p0 * 32760
    r += (p1 - (used & MASK[p1]).bit_count()) * 2184
    used |= BIT[p1]
    r += (p2 - (used & MASK[p2]).bit_count()) * 156
    used |= BIT[p2]
    r += (p3 - (used & MASK[p3]).bit_count()) * 12
    used |= BIT[p3]
    return r + (p4 - (used & MASK[p4]).bit_count())


def rank4(p0, p1, p2, p3):
    used = BIT[p0]
    r = p0 * 2730
    r += (p1 - (used & MASK[p1]).bit_count()) * 182
    used |= BIT[p1]
    r += (p2 - (used & MASK[p2]).bit_count()) * 13
    used |= BIT[p2]
    return r + (p3 - (used & MASK[p3]).bit_count())


def bval(gi, packed, blank):
    key = packed | (blank << 20)
    cache = BCACHE[gi]
    v = cache.get(key)
    if v is None:
        v = BTABLES[gi][rank6(packed & 15, (packed >> 4) & 15,
                               (packed >> 8) & 15, (packed >> 12) & 15,
                               (packed >> 16) & 15, blank)]
        cache[key] = v
    return v


def fval(gi, packed, blank):
    key = packed | (blank << 16)
    cache = FCACHE[gi]
    v = cache.get(key)
    if v is None:
        if gi < 3:
            v = FTABLES[gi][rank5(packed & 15, (packed >> 4) & 15,
                                   (packed >> 8) & 15, (packed >> 12) & 15,
                                   blank)]
        else:
            v = FTABLES[gi][rank4(packed & 15, (packed >> 4) & 15,
                                   (packed >> 8) & 15, blank)]
        cache[key] = v
    return v


def _init(board):
    pos = [0] * 16
    for i, t in enumerate(board):
        pos[t] = i
    blank = pos[0]

    def pack(groups):
        out = []
        for g in groups:
            p = 0
            for i, t in enumerate(g):
                p |= pos[t] << (4 * i)
            out.append(p)
        return out

    bp = pack(BGROUPS)
    fp = pack(FGROUPS)
    bv = [bval(gi, bp[gi], blank) for gi in range(3)]
    fv = [fval(gi, fp[gi], blank) for gi in range(4)]
    return blank, bp, bv, fp, fv


def greedy_ub(board, wn=23, wd=20):
    """Weighted A*: returns the length of a solution (an upper bound)."""
    blank, bp, bv, fp, fv = _init(board)
    hb = sum(bv)
    hf = sum(fv)
    h0 = hb if hb > hf else hf
    code = 0
    for i, t in enumerate(board):
        code |= t << (4 * i)
    bvp = bv[0] | bv[1] << 6 | bv[2] << 12
    fvp = fv[0] | fv[1] << 6 | fv[2] << 12 | fv[3] << 18
    heap = [(wn * h0, 0, code, blank, -1,
             bp[0], bp[1], bp[2], fp[0], fp[1], fp[2], fp[3], bvp, fvp)]
    seen = {code: 0}
    while heap:
        _f, g, code, blank, prev, bp0, bp1, bp2, fp0, fp1, fp2, fp3, \
            bvp, fvp = heapq.heappop(heap)
        if seen.get(code, 999) < g:
            continue
        hb = (bvp & 63) + ((bvp >> 6) & 63) + ((bvp >> 12) & 63)
        hf = ((fvp & 63) + ((fvp >> 6) & 63) + ((fvp >> 12) & 63)
              + ((fvp >> 18) & 63))
        if (hb if hb > hf else hf) == 0:
            return g
        bps = (bp0, bp1, bp2)
        fps = (fp0, fp1, fp2, fp3)
        for nb in ADJ[blank]:
            if nb == prev:
                continue
            t = (code >> (4 * nb)) & 15
            ncode = code ^ (t << (4 * blank)) ^ (t << (4 * nb))
            ng = g + 1
            if seen.get(ncode, 999) <= ng:
                continue
            gi = BTILE_G[t]
            idx = BTILE_I[t]
            npacked = (bps[gi] & ~(15 << (4 * idx))) | (blank << (4 * idx))
            nv = bval(gi, npacked, nb)
            ov = (bvp >> (6 * gi)) & 63
            nbvp = (bvp & ~(63 << (6 * gi))) | (nv << (6 * gi))
            nhb = hb - ov + nv
            fgi = FTILE_G[t]
            fidx = FTILE_I[t]
            fnpacked = (fps[fgi] & ~(15 << (4 * fidx))) | (blank << (4 * fidx))
            fnv = fval(fgi, fnpacked, nb)
            fov = (fvp >> (6 * fgi)) & 63
            nfvp = (fvp & ~(63 << (6 * fgi))) | (fnv << (6 * fgi))
            nhf = hf - fov + fnv
            nh = nhb if nhb > nhf else nhf
            nbps = list(bps)
            nbps[gi] = npacked
            nfps = list(fps)
            nfps[fgi] = fnpacked
            seen[ncode] = ng
            heapq.heappush(heap, (wd * ng + wn * nh, ng, ncode, nb, blank,
                                  nbps[0], nbps[1], nbps[2],
                                  nfps[0], nfps[1], nfps[2], nfps[3],
                                  nbvp, nfvp))


def proof(board, bound):
    """DFS for a solution of length <= bound; returns its length or None."""
    blank, bp, bv, fp, fv = _init(board)
    hb = sum(bv)
    hf = sum(fv)
    h0 = hb if hb > hf else hf
    found = [None]
    tt = {}
    code0 = 0
    for i, t in enumerate(board):
        code0 |= t << (4 * i)
    sys.setrecursionlimit(10000)

    def dfs(blank, prev, g, hb, hf, code):
        old = tt.get(code)
        if old is not None and old <= g:
            return False
        tt[code] = g
        if (hb if hb > hf else hf) == 0:
            found[0] = g
            return True
        ng = g + 1
        for nb in ADJ[blank]:
            if nb == prev:
                continue
            t = board[nb]
            gi = BTILE_G[t]
            idx = BTILE_I[t]
            npacked = (bp[gi] & ~(15 << (4 * idx))) | (blank << (4 * idx))
            nv = bval(gi, npacked, nb)
            nhb = hb - bv[gi] + nv
            fgi = FTILE_G[t]
            fidx = FTILE_I[t]
            fnpacked = (fp[fgi] & ~(15 << (4 * fidx))) | (blank << (4 * fidx))
            fnv = fval(fgi, fnpacked, nb)
            nhf = hf - fv[fgi] + fnv
            nh = nhb if nhb > nhf else nhf
            if ng + nh <= bound:
                ov = bv[gi]
                bv[gi] = nv
                op = bp[gi]
                bp[gi] = npacked
                fov = fv[fgi]
                fv[fgi] = fnv
                fop = fp[fgi]
                fp[fgi] = fnpacked
                board[blank] = t
                board[nb] = 0
                if dfs(nb, blank, ng, nhb, nhf,
                       code ^ (t << (4 * blank)) ^ (t << (4 * nb))):
                    return True
                board[nb] = t
                board[blank] = 0
                bv[gi] = ov
                bp[gi] = op
                fv[fgi] = fov
                fp[fgi] = fop
        return False

    if h0 <= bound:
        dfs(blank, -1, 0, hb, hf, code0)
    return found[0]


def solve(board):
    ub = greedy_ub(board)
    while True:
        found = proof(list(board), ub - 2)
        if found is None:
            return ub
        ub = found


def main():
    in_dir = "/input"
    names = []
    if os.path.isdir(in_dir):
        names = [n for n in os.listdir(in_dir) if n.endswith(".in")]
    if names:
        name = names[0]
        with open(os.path.join(in_dir, name)) as fh:
            text = fh.read()
    else:
        name = None
        text = sys.stdin.read()
    nums = [int(x) for x in text.split()]
    answers = []
    for i in range(0, len(nums) - 15, 16):
        answers.append(str(solve(nums[i:i + 16])))
    out = "\n".join(answers) + ("\n" if answers else "")
    if name is not None:
        os.makedirs("/output", exist_ok=True)
        with open(os.path.join("/output", name[:-3] + ".out"), "w") as fh:
            fh.write(out)
    else:
        sys.stdout.write(out)


if __name__ == "__main__":
    main()
