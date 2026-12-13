"""Fastest exact solver for 64-Maze Blitz, v2.

Reads the batch of mazes from /input/<id>.in and writes one answer per
maze to /output/<id>.out: the fewest steps from S to E, or -1.

Two bidirectional breadth-first searches share one layout: the maze
slice of the input, R rows of C cells each followed by its LF, so the
stride is C + 1 and the newline column is a wall that stops steps from
wrapping between rows.

Wide mazes run on a packed bitboard, one bit per cell in a Python big
integer built by translating the slice to '0'/'1' bytes and parsing it
in base 2. Dilating a frontier is four shifts and three ORs; a shared
remaining mask records every cell either side has claimed, so each
expansion is a dilation, a contact test against the other frontier,
and one AND/XOR pair. The sides expand alternately, their depths never
differ by more than one, and the first dilation that touches the other
frontier crosses an edge of a shortest path, which fixes the answer.
An empty frontier means that side's whole component was explored
without meeting the other side, so the answer is -1. No per-level
frontier size is measured: for a reachable maze the two depths sum to
the answer however they are split, and bit_count on a 14k-bit frontier
costs more than the dilation it would steer.

Narrow mazes (perfect, serpentine and spiral corridors, where the
answer can run to thousands of levels and a bitboard pays full width
for a one-cell frontier) run on cells instead: one bytearray holds
walls, open cells and both sides' visited marks, the smaller frontier
expands one level at a time, and a one-cell frontier walks its
corridor lazily, stepping until a branch, a dead end or contact with
the other side. Straight runs are jumped in one go: C-speed regex
scans find the end of the run and the first side opening above or
below it, so a 117-cell serpentine row costs a few scans instead of
117 Python steps. Contact during a walk or jump is exact by the same
disjoint-visited argument: before it, no path of the current depth sum
or less exists, and the contact step exhibits one.

The switch is measured, not guessed: a maze over 52% open goes to the
bitboard, and so does a sparser maze whose cycle count (edges minus
open cells, both counted on the bitboard) exceeds 1% of its open
cells, which is what separates braided mazes from perfect ones of the
same density. Everything else stays on cells.

Deterministic, standard library only: no network, no clock. The input
and output directories default to /input and /output and may be pointed
elsewhere with MAKEFUN_INPUT_DIR and MAKEFUN_OUTPUT_DIR for local tests.
"""

import os
import re

OPEN = 46  # ord('.')
TAB_BITS = bytes.maketrans(b".#SE\n", b"10110")
TAB_GRID = bytes.maketrans(b"\n", b"#")
NOTOPEN = re.compile(rb"[^.]")
SIDE = {1: re.compile(rb"[.\x01]"), 2: re.compile(rb"[.\x02]")}
OWN_BYTES = {1: b"\x01", 2: b"\x02"}


def solve_bits(open_mask, width, size, s_off, e_off):
    """Bidirectional bitboard BFS; fewest steps from S to E, or -1."""
    fs = 1 << (size - 1 - s_off)
    fe = 1 << (size - 1 - e_off)
    rem = open_mask ^ fs ^ fe
    ds = 0
    de = 0
    w = width
    while True:
        raw = (fs << 1) | (fs >> 1) | (fs << w) | (fs >> w)
        if raw & fe:
            return ds + 1 + de
        fs = raw & rem
        if not fs:
            return -1
        rem ^= fs
        ds += 1
        raw = (fe << 1) | (fe >> 1) | (fe << w) | (fe >> w)
        if raw & fs:
            return de + 1 + ds
        fe = raw & rem
        if not fe:
            return -1
        rem ^= fe
        de += 1


def corridor_jump(grid, w, cell, nb, own, other):
    """Jump along a straight corridor from cell toward nb.

    nb is an open unvisited neighbour and the corridor continues
    straight. Every jumped cell is marked own. Returns (0, target),
    target the last cell jumped to (the first cell with a side opening,
    or the run's last cell), or (1, steps) when the run reaches a cell
    visited by the other side with no branch before it, steps the
    distance from cell to that cell.
    """
    step = nb - cell
    side = SIDE[other]
    own_b = OWN_BYTES[own]
    if step == 1:
        row_end = cell - (cell % w) + w
        m = NOTOPEN.search(grid, nb, row_end)
        p = m.start() if m else row_end
        q = -1
        m = side.search(grid, nb - w, p - w)
        if m:
            q = m.start() + w
        m = side.search(grid, nb + w, p + w)
        if m and (q < 0 or m.start() - w < q):
            q = m.start() - w
        if q >= 0:
            grid[nb:q + 1] = own_b * (q - nb + 1)
            return 0, q
        if p < row_end and grid[p] == other:
            return 1, p - cell
        grid[nb:p] = own_b * (p - nb)
        return 0, p - 1
    if step == -1:
        row_start = cell - (cell % w)
        seg = bytes(grid[row_start:cell][::-1])
        m = NOTOPEN.search(seg)
        run = m.start() if m else len(seg)
        p = cell - 1 - run
        q = -1
        m = side.search(bytes(grid[row_start - w:cell - w][::-1]), 0, run)
        if m:
            q = cell - 1 - m.start()
        m = side.search(bytes(grid[row_start + w:cell + w][::-1]), 0, run)
        if m and (q < 0 or cell - 1 - m.start() > q):
            q = cell - 1 - m.start()
        if q >= 0:
            grid[q:cell] = own_b * (cell - q)
            return 0, q
        if p >= row_start and grid[p] == other:
            return 1, cell - p
        grid[p + 1:cell] = own_b * run
        return 0, p + 1
    if step == w:
        seg = bytes(grid[nb::w])
        m = NOTOPEN.search(seg)
        run = m.start() if m else len(seg)
        p = nb + run * w
        q = -1
        m = side.search(bytes(grid[nb - 1:nb - 1 + run * w:w]))
        if m:
            q = nb + m.start() * w
        m = side.search(bytes(grid[nb + 1:nb + 1 + run * w:w]))
        if m and (q < 0 or nb + m.start() * w < q):
            q = nb + m.start() * w
        if q >= 0:
            grid[nb:q + w:w] = own_b * ((q - nb) // w + 1)
            return 0, q
        if p < len(grid) and grid[p] == other:
            return 1, (p - cell) // w
        grid[nb:p:w] = own_b * run
        return 0, p - w
    seg = bytes(grid[nb::-w])
    m = NOTOPEN.search(seg)
    run = m.start() if m else len(seg)
    p = nb - run * w
    q = -1
    m = side.search(bytes(grid[nb - 1::-w]), 0, run)
    if m:
        q = nb - m.start() * w
    m = side.search(bytes(grid[nb + 1::-w]), 0, run)
    if m and (q < 0 or nb - m.start() * w > q):
        q = nb - m.start() * w
    if q >= 0:
        grid[q:cell:w] = own_b * ((cell - q) // w)
        return 0, q
    if p >= 0 and grid[p] == other:
        return 1, (cell - p) // w
    grid[p + w:cell:w] = own_b * run
    return 0, p + w


def solve_cells(chunk, width, s_off, e_off):
    """Bidirectional cell BFS with lazy corridor walks, or -1."""
    pad = b"#" * width
    grid = bytearray(pad + chunk.translate(TAB_GRID) + pad)
    start = s_off + width
    goal = e_off + width
    grid[start] = 1
    grid[goal] = 2
    front_s = [start]
    front_e = [goal]
    ds = 0
    de = 0
    w = width
    jump_cooldown = 0
    short_streak = 0
    while True:
        if len(front_s) < len(front_e) or (
            len(front_s) == len(front_e) and ds <= de
        ):
            front, own, other, depth, odepth = front_s, 1, 2, ds, de
            side_s = True
        else:
            front, own, other, depth, odepth = front_e, 2, 1, de, ds
            side_s = False
        if len(front) == 1:
            cell = front[0]
            d = depth
            walked = 0
            prev_step = 0
            while walked < 256:
                nb = -1
                contact = False
                branch = False
                x = cell - 1
                v = grid[x]
                if v == OPEN or v == other:
                    nb = x
                    contact = v == other
                x = cell + 1
                v = grid[x]
                if v == OPEN or v == other:
                    if nb >= 0:
                        branch = True
                    else:
                        nb = x
                        contact = v == other
                x = cell - w
                v = grid[x]
                if v == OPEN or v == other:
                    if nb >= 0:
                        branch = True
                    else:
                        nb = x
                        contact = v == other
                x = cell + w
                v = grid[x]
                if v == OPEN or v == other:
                    if nb >= 0:
                        branch = True
                    else:
                        nb = x
                        contact = v == other
                if nb < 0:
                    return -1
                if branch:
                    break
                step = nb - cell
                if (
                    not contact
                    and step == prev_step
                    and jump_cooldown == 0
                    and grid[nb + step] == OPEN
                    and grid[nb + 2 * step] == OPEN
                ):
                    kind, val = corridor_jump(grid, w, cell, nb, own, other)
                    if kind:
                        return d + val + odepth
                    jump_len = abs(val - cell)
                    if step == w or step == -w:
                        jump_len //= w
                    d += jump_len
                    walked += jump_len
                    cell = val
                    prev_step = step
                    if jump_len < 6:
                        short_streak += 1
                        if short_streak >= 3:
                            jump_cooldown = 128
                            short_streak = 0
                    else:
                        short_streak = 0
                    continue
                if jump_cooldown:
                    jump_cooldown -= 1
                prev_step = step
                d += 1
                walked += 1
                if contact:
                    return d + odepth
                grid[nb] = own
                cell = nb
            else:
                if side_s:
                    front_s, ds = [cell], d
                else:
                    front_e, de = [cell], d
                continue
            front = [cell]
            depth = d
        nxt = []
        append = nxt.append
        nd = depth + 1
        for cell in front:
            nb = cell - 1
            v = grid[nb]
            if v == OPEN:
                grid[nb] = own
                append(nb)
            elif v == other:
                return nd + odepth
            nb = cell + 1
            v = grid[nb]
            if v == OPEN:
                grid[nb] = own
                append(nb)
            elif v == other:
                return nd + odepth
            nb = cell - w
            v = grid[nb]
            if v == OPEN:
                grid[nb] = own
                append(nb)
            elif v == other:
                return nd + odepth
            nb = cell + w
            v = grid[nb]
            if v == OPEN:
                grid[nb] = own
                append(nb)
            elif v == other:
                return nd + odepth
        if not nxt:
            return -1
        if side_s:
            front_s, ds = nxt, nd
        else:
            front_e, de = nxt, nd


def solve_batch(data):
    """Parse the whole input batch and return the answer lines."""
    nl = data.find(b"\n")
    total = int(data[:nl])
    pos = nl + 1
    answers = []
    append = answers.append
    for _ in range(total):
        nl = data.find(b"\n", pos)
        sp = data.find(b" ", pos)
        rows = int(data[pos:sp])
        cols = int(data[sp + 1:nl])
        pos = nl + 1
        width = cols + 1
        size = rows * width
        chunk = data[pos:pos + size]
        pos += size
        open_mask = int(chunk.translate(TAB_BITS), 2)
        s_off = chunk.find(b"S")
        e_off = chunk.find(b"E")
        verts = open_mask.bit_count()
        if verts * 25 > size * 13:
            ans = solve_bits(open_mask, width, size, s_off, e_off)
        elif size >= 1500 and (
            (open_mask & (open_mask >> 1)).bit_count()
            + (open_mask & (open_mask >> width)).bit_count()
            - verts
        ) * 100 > verts:
            ans = solve_bits(open_mask, width, size, s_off, e_off)
        else:
            ans = solve_cells(chunk, width, s_off, e_off)
        append(str(ans))
    return answers


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    names = sorted(p for p in os.listdir(in_dir) if p.endswith(".in"))
    name = names[0]
    with open(os.path.join(in_dir, name), "rb") as handle:
        data = handle.read()
    answers = solve_batch(data)
    os.makedirs(out_dir, exist_ok=True)
    with open(
        os.path.join(out_dir, name[:-3] + ".out"), "w", encoding="utf-8"
    ) as handle:
        handle.write("\n".join(answers) + "\n")


if __name__ == "__main__":
    main()
