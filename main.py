"""Fastest exact solver for 64-Maze Blitz, v3.

Reads the batch of mazes from /input/<id>.in and writes one answer per
maze to /output/<id>.out: the fewest steps from S to E, or -1.

Two bidirectional breadth-first searches share one layout: the maze
slice of the input, R rows of C cells each followed by its LF, so the
stride is C + 1 and the newline column is a wall that stops steps from
wrapping between rows.

First a monotone fast exit: if a path using only steps toward E
exists, found by a row or column bitset DP whose horizontal smear is
one carry trick, the answer is the Manhattan distance, the lower
bound, so it is exact and no search runs at all.

Wide mazes run on a bipartite bitboard. The stride is made odd
(padding one wall column when C is odd), so index parity is checker
parity and the maze splits into two half-size big integers, one per
colour, parsed from the even and odd bytes of the translated slice.
Dilating a frontier crosses to the other colour with three shifts
and three ORs; a shared remaining mask per colour records every cell
either side has claimed. The sides expand alternately, their depths
never differ by more than one, and the first dilation that touches
the other frontier crosses an edge of a shortest path, which fixes
the answer. Contact can only happen on one side's expansions, the
side fixed by the parity of S against E, so the other side skips the
test. An empty frontier means that side's whole component was
explored without meeting the other side, so the answer is -1.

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
open cells, both counted on the bipartite boards) exceeds 1% of its
open cells, which is what separates braided mazes from perfect ones
of the same density. Everything else stays on cells.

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


def monotone(bits, width, r_s, c_s, r_e, c_e):
    """Manhattan distance if a toward-E-only path exists, else None.

    DP over the rows (or columns, whichever is fewer) between S and E:
    dp holds the columns reachable in the current row, and the carry
    trick smears each reachable cell along its open run toward E's
    column in one arithmetic step, since a wall bit stops the carry.
    """
    dr = abs(r_e - r_s)
    dc = abs(c_e - c_s)
    dp = 1
    if dr <= dc:
        lo = c_s if c_s < c_e else c_e
        w = dc + 1
        rev = c_e > c_s
        pos = r_s * width + lo
        step = width if r_e >= r_s else -width
        for _ in range(dr + 1):
            seg = bits[pos:pos + w]
            m = int(seg[::-1], 2) if rev else int(seg, 2)
            x = dp & m
            if not x:
                return None
            dp = (((m + x) ^ m) & m) | x
            pos += step
        return dr + dc if (dp >> dc) & 1 else None
    lo = r_s if r_s < r_e else r_e
    w = dr + 1
    rev = r_e > r_s
    pos = lo * width + c_s
    step = 1 if c_e >= c_s else -1
    span = w * width
    for _ in range(dc + 1):
        seg = bits[pos:pos + span:width]
        m = int(seg[::-1], 2) if rev else int(seg, 2)
        x = dp & m
        if not x:
            return None
        dp = (((m + x) ^ m) & m) | x
        pos += step
    return dr + dc if (dp >> dr) & 1 else None


def boards(chunk, bits, width, r_s, r_e, s_off, e_off, size):
    """Parse the bipartite boards and the route counts.

    Returns (rem_e, rem_o, m, a_even, p_s, p_e, f_s, f_e, verts,
    cycles): remaining masks with S and E already claimed, the half
    stride, which dilation formula the even board uses, each side's
    colour and frontier bit, the open cell count, and the cycle count
    (edges minus open cells, counted only when the route needs it).
    """
    if width % 2 == 0:
        bits = chunk.replace(b"\n", b"\n#").translate(TAB_BITS)
        s_off += r_s
        e_off += r_e
        width += 1
    m = (width - 1) // 2
    even_b = bits[::2]
    odd_b = bits[1::2]
    rem_e = int(even_b, 2)
    rem_o = int(odd_b, 2)
    verts = rem_e.bit_count() + rem_o.bit_count()
    cycles = 0
    if verts * 25 <= size * 13 and size >= 1500:
        dlen = len(even_b) - len(odd_b)
        cycles = (
            (rem_e & (rem_o << dlen)).bit_count()
            + (rem_o & (rem_e << (1 - dlen))).bit_count()
            + (rem_e & (rem_o << (m + dlen))).bit_count()
            + (rem_o & (rem_e << (m + 1 - dlen))).bit_count()
            - verts
        )
    # Bit positions run from the last cell, so the two dilation
    # formulas swap with the board length difference.
    a_even = len(odd_b) == len(even_b)
    p_s = s_off & 1
    p_e = e_off & 1
    if p_s:
        f_s = 1 << (len(odd_b) - 1 - s_off // 2)
        rem_o ^= f_s
    else:
        f_s = 1 << (len(even_b) - 1 - s_off // 2)
        rem_e ^= f_s
    if p_e:
        f_e = 1 << (len(odd_b) - 1 - e_off // 2)
        rem_o ^= f_e
    else:
        f_e = 1 << (len(even_b) - 1 - e_off // 2)
        rem_e ^= f_e
    return rem_e, rem_o, m, a_even, p_s, p_e, f_s, f_e, verts, cycles


def solve_bits(board):
    """Bidirectional bipartite bitboard BFS; fewest steps, or -1."""
    rem_e, rem_o, m, a_even, p_s, p_e, f_s, f_e = board[:8]
    contact_s = (p_s ^ p_e) == 1
    d_s = 0
    d_e = 0
    while True:
        if (p_s == 0) == a_even:
            raw = f_s | (f_s << 1) | (f_s >> m) | (f_s << (m + 1))
        else:
            raw = f_s | (f_s >> 1) | (f_s >> (m + 1)) | (f_s << m)
        if contact_s and raw & f_e:
            return d_s + 1 + d_e
        if p_s:
            f_s = raw & rem_e
            if not f_s:
                return -1
            rem_e ^= f_s
        else:
            f_s = raw & rem_o
            if not f_s:
                return -1
            rem_o ^= f_s
        p_s ^= 1
        d_s += 1
        if (p_e == 0) == a_even:
            raw = f_e | (f_e << 1) | (f_e >> m) | (f_e << (m + 1))
        else:
            raw = f_e | (f_e >> 1) | (f_e >> (m + 1)) | (f_e << m)
        if not contact_s and raw & f_s:
            return d_e + 1 + d_s
        if p_e:
            f_e = raw & rem_e
            if not f_e:
                return -1
            rem_e ^= f_e
        else:
            f_e = raw & rem_o
            if not f_e:
                return -1
            rem_o ^= f_e
        p_e ^= 1
        d_e += 1


def solve_bits_full(open_mask, width, size, s_off, e_off):
    """Bidirectional full bitboard BFS for small mazes, or -1."""
    f_s = 1 << (size - 1 - s_off)
    f_e = 1 << (size - 1 - e_off)
    rem = open_mask ^ f_s ^ f_e
    d_s = 0
    d_e = 0
    w = width
    while True:
        raw = (f_s << 1) | (f_s >> 1) | (f_s << w) | (f_s >> w)
        if raw & f_e:
            return d_s + 1 + d_e
        f_s = raw & rem
        if not f_s:
            return -1
        rem ^= f_s
        d_s += 1
        raw = (f_e << 1) | (f_e >> 1) | (f_e << w) | (f_e >> w)
        if raw & f_s:
            return d_e + 1 + d_s
        f_e = raw & rem
        if not f_e:
            return -1
        rem ^= f_e
        d_e += 1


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
        s_off = chunk.find(b"S")
        e_off = chunk.find(b"E")
        r_s, c_s = divmod(s_off, width)
        r_e, c_e = divmod(e_off, width)
        if abs(r_e - r_s) + abs(c_e - c_s) == 1:
            append("1")
            continue
        # An isolated S or E settles the maze without any search.
        if (
            (c_s == 0 or chunk[s_off - 1] == 35)
            and (c_s == cols - 1 or chunk[s_off + 1] == 35)
            and (r_s == 0 or chunk[s_off - width] == 35)
            and (r_s == rows - 1 or chunk[s_off + width] == 35)
        ) or (
            (c_e == 0 or chunk[e_off - 1] == 35)
            and (c_e == cols - 1 or chunk[e_off + 1] == 35)
            and (r_e == 0 or chunk[e_off - width] == 35)
            and (r_e == rows - 1 or chunk[e_off + width] == 35)
        ):
            append("-1")
            continue
        bits = chunk.translate(TAB_BITS)
        if size < 800:
            open_mask = int(bits, 2)
            if open_mask.bit_count() * 25 > size * 13:
                ans = solve_bits_full(open_mask, width, size, s_off, e_off)
            else:
                ans = solve_cells(chunk, width, s_off, e_off)
            append(str(ans))
            continue
        ans = None
        # A dense-looking head tries the monotone exit before the
        # boards are parsed; the exact density gate below tries it
        # for mazes whose head misleads.
        tried = bits.count(b"1", 0, 512) > 333
        if tried:
            ans = monotone(bits, width, r_s, c_s, r_e, c_e)
            if ans is not None:
                append(str(ans))
                continue
        board = boards(chunk, bits, width, r_s, r_e, s_off, e_off, size)
        verts = board[8]
        if not tried and verts * 20 > size * 13:
            ans = monotone(bits, width, r_s, c_s, r_e, c_e)
        if ans is None:
            if verts * 25 > size * 13 or board[9] * 100 > verts:
                ans = solve_bits(board)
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
