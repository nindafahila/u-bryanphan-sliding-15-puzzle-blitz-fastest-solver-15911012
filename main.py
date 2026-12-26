"""Sliding 15-puzzle: exact minimum number of single-tile slides.

Method
------
A* search (bucket queue ordered by f, then by larger g) with an admissible
heuristic built from additive (disjoint) pattern databases.

Three partitions of the 15 tiles into three groups of five are used.  For
each group a pattern-database table gives, for every placement of the
group's tiles, the fewest moves of those tiles needed to bring them home
(the blank's position is minimised out).  Summing the three groups of one
partition is a lower bound on the true distance, because every slide moves
a tile of exactly one group.  Each partition is also read on the board
transposed across the main diagonal (which fixes the solved board), giving
six lower bounds in all; the heuristic is their maximum.

The tables are stored in table.txt as the residual over the Manhattan
distance of the group's tiles (pattern value minus Manhattan sum), zlib
compressed and base64 encoded as text.  The Manhattan total of the whole
board is maintained incrementally during the search, so a division's bound
is Manhattan total plus the sum of its three residuals.

The first partition (both readings) is maintained incrementally for every
generated child.  The other partitions are evaluated lazily: a child is
queued by the first partition's bound, and the remaining bounds are only
computed when the node reaches the front of the queue (or immediately, for
children already close to the front).  A node whose full bound exceeds its
queue position is re-queued at the full bound.  This is exact: the search
only ends when the solved board is taken from the front of the queue, at
which point no queued or unexplored board can lead to a shorter solution.

Input: one or more boards back to back, each 4 lines of 4 space-separated
integers (0 is the blank).  Output: one integer per board, the minimum
number of slides to reach 1 2 3 4 / 5 6 7 8 / 9 10 11 12 / 13 14 15 0.
In the grader the boards are read from the single file in /input and the
answers written to the matching file in /output; with no /input file the
program reads standard input and writes standard output.
"""

import base64
import os
import sys
import zlib

# Three partitions of the tiles into groups of five (digit order in the
# tables is the order listed here, which is sorted order).
PARTITIONS = (
    ((1, 2, 3, 5, 6), (4, 7, 8, 11, 12), (9, 10, 13, 14, 15)),
    ((1, 5, 6, 9, 10), (2, 3, 4, 7, 8), (11, 12, 13, 14, 15)),
    ((1, 2, 3, 4, 7), (5, 6, 9, 10, 13), (8, 11, 12, 14, 15)),
)

# TRANS[p] is the cell p reflected across the main diagonal.
TRANS = tuple((p % 4) * 4 + p // 4 for p in range(16))
# TMAP[t] is the tile whose home is the reflection of tile t's home.
TMAP = [0] * 16
for _t in range(1, 16):
    _hr, _hc = divmod(_t - 1, 4)
    TMAP[_t] = _hc * 4 + _hr + 1

# NBINFO[blank]: (neighbour cell, bit shift of neighbour, blank-neighbour,
# TRANS[blank]-TRANS[neighbour]) for each cell the blank can swap with.
NBINFO = []
for _blank in range(16):
    _r, _c = divmod(_blank, 4)
    _lst = []
    for _dr, _dc in ((-1, 0), (1, 0), (0, -1), (0, 1)):
        _nr, _nc = _r + _dr, _c + _dc
        if 0 <= _nr < 4 and 0 <= _nc < 4:
            _nb = _nr * 4 + _nc
            _lst.append((_nb, 4 * _nb, _blank - _nb, TRANS[_blank] - TRANS[_nb]))
    NBINFO.append(tuple(_lst))

# MANH_DELTA[tile][blank * 16 + neighbour]: change in the board's Manhattan
# total when `tile` slides from `neighbour` into `blank`.
MANH_DELTA = [[0] * 256 for _ in range(16)]
for _tile in range(1, 16):
    _hr, _hc = divmod(_tile - 1, 4)
    for _blank in range(16):
        for _nb in range(16):
            MANH_DELTA[_tile][_blank * 16 + _nb] = (
                abs(_blank // 4 - _hr) + abs(_blank % 4 - _hc)
                - abs(_nb // 4 - _hr) - abs(_nb % 4 - _hc)
            )


def load_tables():
    """Return (division_tables, coef_d, coef_t, first_info).

    division_tables[d] is the tuple of three residual tables for division
    d (divisions are partition 0 normal, partition 0 transposed,
    partition 1 normal, and so on).  All group indices of all divisions
    are packed into one integer, 20 bits per group index (five 4-bit cell
    positions).  When a tile slides, the packed integer changes by
    delta * coef_d[tile] + trans_delta * coef_t[tile], where delta is
    blank-neighbour and trans_delta its reflection.  first_info[tile]
    describes the tile's slots in the first two divisions, which are
    maintained incrementally: (table, place, offset) for each.
    """
    here = os.path.dirname(os.path.abspath(__file__))
    with open(os.path.join(here, "table.txt"), "rb") as fh:
        raw = zlib.decompress(base64.b64decode(fh.read()))
    size = 1 << 20
    tables = [memoryview(raw)[i * size:(i + 1) * size] for i in range(9)]

    division_tables = []
    coef_d = [0] * 16
    coef_t = [0] * 16
    first_slots = {}
    division = 0
    for pi, groups in enumerate(PARTITIONS):
        group_tables = tuple(tables[pi * 3:pi * 3 + 3])
        for mirror in (False, True):
            division_tables.append(group_tables)
            for gi, group in enumerate(groups):
                slot = division * 3 + gi
                for k, tile in enumerate(group):
                    place = 1 << (4 * k)
                    if not mirror:
                        coef_d[tile] += place << (20 * slot)
                        if division < 2:
                            first_slots.setdefault(tile, []).append(
                                (group_tables[gi], place, 20 * slot))
                    else:
                        coef_t[TMAP[tile]] += place << (20 * slot)
                        if division < 2:
                            first_slots.setdefault(TMAP[tile], []).append(
                                (group_tables[gi], place, 20 * slot))
            division += 1
    first_info = [None] * 16
    for tile in range(1, 16):
        a, b = first_slots[tile]
        first_info[tile] = (a[0], a[1], a[2], b[0], b[1], b[2])
    return division_tables, coef_d, coef_t, first_info


DIV_TABLES, COEF_D, COEF_T, FIRST_INFO = load_tables()
N_DIV = len(DIV_TABLES)
MASK = (1 << 20) - 1


def solve(board):
    """Minimum number of slides to solve one board (list of 16 ints)."""
    pos = [0] * 16
    for i, t in enumerate(board):
        pos[t] = i
    manh = 0
    for tile in range(1, 16):
        hr, hc = divmod(tile - 1, 4)
        manh += abs(pos[tile] // 4 - hr) + abs(pos[tile] % 4 - hc)
    if manh == 0:
        return 0

    packed = 0
    residuals = []
    division = 0
    for groups in PARTITIONS:
        for mirror in (False, True):
            tables = DIV_TABLES[division]
            total = 0
            for gi, group in enumerate(groups):
                idx = 0
                for k, tile in enumerate(group):
                    cell = TRANS[pos[TMAP[tile]]] if mirror else pos[tile]
                    idx |= cell << (4 * k)
                packed |= idx << (20 * (division * 3 + gi))
                total += tables[gi][idx]
            residuals.append(total)
            division += 1
    bound = manh + max(residuals)

    board_int = 0
    for i, t in enumerate(board):
        board_int |= t << (4 * i)

    # Bucket queue indexed by (f << 7) | (127 - g): smallest f first,
    # and among equal f the largest g (deepest) first.
    buckets = [None] * 16384
    start = (bound << 7) | 127
    # Node: board, packed indices, blank, previous blank, g, Manhattan
    # total, residual of division 0, residual of division 1, evaluated.
    buckets[start] = [(board_int, packed, pos[0], -1, 0,
                       manh, residuals[0], residuals[1], 1)]
    best = {board_int: 0}
    cur = start
    coef_d = COEF_D
    coef_t = COEF_T
    first_info = FIRST_INFO
    div_tables = DIV_TABLES
    manh_delta = MANH_DELTA

    while True:
        while cur < 16384 and not buckets[cur]:
            cur += 1
        if cur >= 16384:
            return -1
        b, packed, blank, prev, g, manh, res_a, res_b, evaluated = \
            buckets[cur].pop()
        if best.get(b, 999) < g:
            continue
        cur_f = cur >> 7
        if not evaluated:
            full_res = res_a if res_a >= res_b else res_b
            p = packed >> 120
            for di in range(2, N_DIV):
                tables = div_tables[di]
                res = (tables[0][p & MASK] + tables[1][(p >> 20) & MASK]
                       + tables[2][(p >> 40) & MASK])
                if res > full_res:
                    full_res = res
                p >>= 60
            if g + manh + full_res > cur_f:
                bi = ((g + manh + full_res) << 7) | (127 - g)
                node = (b, packed, blank, prev, g, manh, res_a, res_b, 1)
                bl = buckets[bi]
                if bl is None:
                    buckets[bi] = [node]
                else:
                    bl.append(node)
                if bi < cur:
                    cur = bi
                continue
        if manh == 0:
            return g
        ng = g + 1
        shift_blank = 4 * blank
        for nb, shift_nb, delta, trans_delta in NBINFO[blank]:
            if nb == prev:
                continue
            tile = (b >> shift_nb) & 15
            new_board = b ^ (tile << shift_nb) ^ (tile << shift_blank)
            if best.get(new_board, 999) <= ng:
                continue
            table_a, place_a, off_a, table_b, place_b, off_b = \
                first_info[tile]
            old_a = (packed >> off_a) & MASK
            new_a = old_a + delta * place_a
            new_res_a = res_a - table_a[old_a] + table_a[new_a]
            old_b = (packed >> off_b) & MASK
            new_b = old_b + trans_delta * place_b
            new_res_b = res_b - table_b[old_b] + table_b[new_b]
            new_manh = manh + manh_delta[tile][blank * 16 + nb]
            new_res = new_res_a if new_res_a >= new_res_b else new_res_b
            new_h = new_manh + new_res
            best[new_board] = ng
            new_packed = packed + delta * coef_d[tile] \
                + trans_delta * coef_t[tile]
            evaluated = 1 if new_manh == 0 else 0
            if not evaluated and ng + new_h <= cur_f + 1:
                # Close to the front: evaluate the remaining divisions
                # now instead of paying a re-queue later.
                full_res = new_res
                p = new_packed >> 120
                for di in range(2, N_DIV):
                    tables = div_tables[di]
                    res = (tables[0][p & MASK] + tables[1][(p >> 20) & MASK]
                           + tables[2][(p >> 40) & MASK])
                    if res > full_res:
                        full_res = res
                    p >>= 60
                new_h = new_manh + full_res
                evaluated = 1
            bi = ((ng + new_h) << 7) | (127 - ng)
            node = (new_board, new_packed, nb, blank, ng,
                    new_manh, new_res_a, new_res_b, evaluated)
            bl = buckets[bi]
            if bl is None:
                buckets[bi] = [node]
            else:
                bl.append(node)
            if bi < cur:
                cur = bi


def main():
    in_dir = "/input"
    in_name = None
    if os.path.isdir(in_dir):
        for name in sorted(os.listdir(in_dir)):
            if name.endswith(".in"):
                in_name = name
                break
    if in_name is not None:
        with open(os.path.join(in_dir, in_name), "rb") as fh:
            data = fh.read()
    else:
        data = sys.stdin.buffer.read()
    numbers = list(map(int, data.split()))
    answers = []
    for i in range(0, len(numbers) - 15, 16):
        answers.append(str(solve(numbers[i:i + 16])))
    out = ("\n".join(answers) + "\n") if answers else ""
    if in_name is not None:
        os.makedirs("/output", exist_ok=True)
        out_path = os.path.join("/output", in_name[:-3] + ".out")
        with open(out_path, "w", encoding="utf-8") as fh:
            fh.write(out)
        os.chmod(out_path, 0o644)
    else:
        sys.stdout.write(out)


if __name__ == "__main__":
    main()
