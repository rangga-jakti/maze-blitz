"""64-Maze Blitz solver v5: fewest S-to-E steps per maze, or -1.

Reads /input/<id>.in, writes /output/<id>.out (env overrides for
local tests). No re import: it costs more CPU than the practice
solve, so corridor scans use bytes.find. Routes: monotone bitset
DP proving the Manhattan bound, bidirectional BFS on a bipartite
bitboard for wide mazes, bidirectional cell BFS with lazy corridor
walks for narrow ones. Over 52% open, or cycles over 1% of open
cells, goes bitboard. So does a sparse maze whose horizontal and
vertical open-edge counts are balanced (ratio under 1.6): perfect
mazes look like that and bitboard dilation beats cell walks there,
while serpentine and spiral corridors are lopsided and keep the
corridor jumps, which bitboard rounds would crawl through.
"""

import os

OPEN = 46
TAB_BITS = bytes.maketrans(b".#SE\n", b"10110")
TAB_GRID = bytes.maketrans(b"\n", b"#")
BAD = (b"#", b"\x01", b"\x02")
SIDE = {1: (b".", b"\x01"), 2: (b".", b"\x02")}
OWN = {1: b"\x01", 2: b"\x02"}


def monotone(bits, width, r_s, c_s, r_e, c_e):
    """Manhattan distance if a toward-E-only path exists, else None.

    Row (or column) DP: dp is the reachable set in the current line,
    and one carry trick smears it along each open run toward E.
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
    """Bipartite boards plus open-cell and cycle counts.

    Returns remaining masks (S and E claimed), half stride, which
    dilation formula the even board uses, each side's colour and
    frontier bit, open count, cycles (edges minus open cells), and
    horizontal and vertical edge counts, the last three counted only
    when the route choice needs them.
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
    h_edges = 0
    v_edges = 0
    if verts * 25 <= size * 13 and size >= 1500:
        dlen = len(even_b) - len(odd_b)
        h_edges = (
            (rem_e & (rem_o << dlen)).bit_count()
            + (rem_o & (rem_e << (1 - dlen))).bit_count()
        )
        v_edges = (
            (rem_e & (rem_o << (m + dlen))).bit_count()
            + (rem_o & (rem_e << (m + 1 - dlen))).bit_count()
        )
        cycles = h_edges + v_edges - verts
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
    return rem_e, rem_o, m, a_even, p_s, p_e, f_s, f_e, verts, cycles, h_edges, v_edges


def solve_bits(board):
    """Bidirectional bipartite bitboard BFS, unrolled two rounds.

    Sides expand alternately, depths within one, so the first
    dilation touching the other frontier crosses a shortest path.
    Contact can only occur on one side's expansions (fixed by the
    S/E parity), so the other side skips the test. The frontier
    term stays: a horizontal neighbour lands on the same slot of
    the other colour's board.
    """
    rem_e, rem_o, m, a_even, p_s, p_e, f_s, f_e = board[:8]
    contact_s = (p_s ^ p_e) == 1
    s_a = (p_s == 0) == a_even
    e_a = (p_e == 0) == a_even
    mp1 = m + 1
    d = 0
    while True:
        # Round pair, first half: S then E at depth d.
        if s_a:
            raw = f_s | (f_s << 1) | (f_s >> m) | (f_s << mp1)
        else:
            raw = f_s | (f_s >> 1) | (f_s >> mp1) | (f_s << m)
        if contact_s and raw & f_e:
            return 2 * d + 1
        if p_s:
            f_s = raw & rem_e
            rem_e ^= f_s
        else:
            f_s = raw & rem_o
            rem_o ^= f_s
        if not f_s:
            return -1
        if e_a:
            raw = f_e | (f_e << 1) | (f_e >> m) | (f_e << mp1)
        else:
            raw = f_e | (f_e >> 1) | (f_e >> mp1) | (f_e << m)
        if not contact_s and raw & f_s:
            return 2 * d + 2
        if p_e:
            f_e = raw & rem_e
            rem_e ^= f_e
        else:
            f_e = raw & rem_o
            rem_o ^= f_e
        if not f_e:
            return -1
        # Second half: colours and formulas both flipped.
        if s_a:
            raw = f_s | (f_s >> 1) | (f_s >> mp1) | (f_s << m)
        else:
            raw = f_s | (f_s << 1) | (f_s >> m) | (f_s << mp1)
        if contact_s and raw & f_e:
            return 2 * d + 3
        if p_s:
            f_s = raw & rem_o
            rem_o ^= f_s
        else:
            f_s = raw & rem_e
            rem_e ^= f_s
        if not f_s:
            return -1
        if e_a:
            raw = f_e | (f_e >> 1) | (f_e >> mp1) | (f_e << m)
        else:
            raw = f_e | (f_e << 1) | (f_e >> m) | (f_e << mp1)
        if not contact_s and raw & f_s:
            return 2 * d + 4
        if p_e:
            f_e = raw & rem_o
            rem_o ^= f_e
        else:
            f_e = raw & rem_e
            rem_e ^= f_e
        if not f_e:
            return -1
        d += 2


def solve_bits_full(open_mask, width, size, s_off, e_off):
    """Bidirectional full bitboard BFS for small mazes."""
    f_s = 1 << (size - 1 - s_off)
    f_e = 1 << (size - 1 - e_off)
    rem = open_mask ^ f_s ^ f_e
    d = 0
    w = width
    while True:
        raw = f_s | (f_s << 1) | (f_s >> 1) | (f_s << w) | (f_s >> w)
        if raw & f_e:
            return 2 * d + 1
        f_s = raw & rem
        if not f_s:
            return -1
        rem ^= f_s
        raw = f_e | (f_e << 1) | (f_e >> 1) | (f_e << w) | (f_e >> w)
        if raw & f_s:
            return 2 * d + 2
        f_e = raw & rem
        if not f_e:
            return -1
        rem ^= f_e
        d += 1


def fmin(buf, subs, lo, hi):
    """First index in buf[lo:hi] holding any of subs, or -1."""
    best = -1
    for s in subs:
        i = buf.find(s, lo, hi)
        if i >= 0 and (best < 0 or i < best):
            best = i
    return best


def corridor_jump(grid, w, cell, nb, own, other):
    """Jump a straight corridor from cell toward open neighbour nb.

    Marks jumped cells own. Returns (0, target), target the first
    cell with a side opening or the run's last cell, or (1, steps)
    when the run reaches the other side's mark with no branch
    before it, steps the distance from cell to that cell. Scans
    are bytes.find over the run and its two side lines.
    """
    step = nb - cell
    side = SIDE[other]
    own_b = OWN[own]
    if step == 1:
        row_end = cell - (cell % w) + w
        p = fmin(grid, BAD, nb, row_end)
        if p < 0:
            p = row_end
        q = -1
        i = fmin(grid, side, nb - w, p - w)
        if i >= 0:
            q = i + w
        i = fmin(grid, side, nb + w, p + w)
        if i >= 0 and (q < 0 or i - w < q):
            q = i - w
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
        run = fmin(seg, BAD, 0, len(seg))
        if run < 0:
            run = len(seg)
        p = cell - 1 - run
        q = -1
        i = fmin(bytes(grid[row_start - w:cell - w][::-1]), side, 0, run)
        if i >= 0:
            q = cell - 1 - i
        i = fmin(bytes(grid[row_start + w:cell + w][::-1]), side, 0, run)
        if i >= 0 and (q < 0 or cell - 1 - i > q):
            q = cell - 1 - i
        if q >= 0:
            grid[q:cell] = own_b * (cell - q)
            return 0, q
        if p >= row_start and grid[p] == other:
            return 1, cell - p
        grid[p + 1:cell] = own_b * run
        return 0, p + 1
    if step == w:
        seg = bytes(grid[nb::w])
        run = fmin(seg, BAD, 0, len(seg))
        if run < 0:
            run = len(seg)
        p = nb + run * w
        q = -1
        i = fmin(bytes(grid[nb - 1:nb - 1 + run * w:w]), side, 0, run)
        if i >= 0:
            q = nb + i * w
        i = fmin(bytes(grid[nb + 1:nb + 1 + run * w:w]), side, 0, run)
        if i >= 0 and (q < 0 or nb + i * w < q):
            q = nb + i * w
        if q >= 0:
            grid[nb:q + w:w] = own_b * ((q - nb) // w + 1)
            return 0, q
        if p < len(grid) and grid[p] == other:
            return 1, (p - cell) // w
        grid[nb:p:w] = own_b * run
        return 0, p - w
    seg = bytes(grid[nb::-w])
    run = fmin(seg, BAD, 0, len(seg))
    if run < 0:
        run = len(seg)
    p = nb - run * w
    q = -1
    i = fmin(bytes(grid[nb - 1::-w]), side, 0, run)
    if i >= 0:
        q = nb - i * w
    i = fmin(bytes(grid[nb + 1::-w]), side, 0, run)
    if i >= 0 and (q < 0 or nb - i * w > q):
        q = nb - i * w
    if q >= 0:
        grid[q:cell:w] = own_b * ((cell - q) // w)
        return 0, q
    if p >= 0 and grid[p] == other:
        return 1, (cell - p) // w
    grid[p + w:cell:w] = own_b * run
    return 0, p + w


def solve_cells(chunk, width, s_off, e_off):
    """Bidirectional cell BFS with lazy corridor walks."""
    pad = b"#" * width
    grid = bytearray(pad + chunk.translate(TAB_GRID) + pad)
    start = s_off + width
    goal = e_off + width
    grid[start] = 1
    grid[goal] = 2
    front_s = [start]
    front_e = [goal]
    ns = 1
    ne = 1
    ds = 0
    de = 0
    w = width
    jump_cooldown = 0
    short_streak = 0
    while True:
        if ns < ne or (ns == ne and ds <= de):
            front, own, other, depth, odepth, nf = front_s, 1, 2, ds, de, ns
            side_s = True
        else:
            front, own, other, depth, odepth, nf = front_e, 2, 1, de, ds, ne
            side_s = False
        if nf == 1:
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
            front_s, ds, ns = nxt, nd, len(nxt)
        else:
            front_e, de, ne = nxt, nd, len(nxt)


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
            if (
                verts * 25 > size * 13
                or board[9] * 100 > verts
                or (board[10] * 5 < board[11] * 8 and board[11] * 5 < board[10] * 8)
            ):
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
