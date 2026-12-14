"""64-Maze Blitz solver v6: v5 algorithms, lazy-compiled tiers.

Identical routing and solvers to v5 (bipartite bitboard BFS, lazy
corridor cell BFS, monotone bitset DP, edge-balance routing). The
corridor tier, the monotone tier and the small-maze tier ship as
string literals and compile on first use only, so a run whose mazes
never take those routes never pays their compile time. Top entries
on this board are slim two-tier lazy-compile solvers; v5 at 18085
bytes paid about 4.8 ms local compile before solving anything.
"""

import os

OPEN = 46
TAB_BITS = bytes.maketrans(b".#SE\n", b"10110")
TAB_GRID = bytes.maketrans(b"\n", b"#")
BAD = (b"#", b"\x01", b"\x02")
SIDE = {1: (b".", b"\x01"), 2: (b".", b"\x02")}
OWN = {1: b"\x01", 2: b"\x02"}

def boards(chunk, bits, width, r_s, r_e, s_off, e_off, size):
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

_C = 'def fmin(buf, subs, lo, hi):\n    best = -1\n    for s in subs:\n        i = buf.find(s, lo, hi)\n        if i >= 0 and (best < 0 or i < best):\n            best = i\n    return best\n\n\ndef corridor_jump(grid, w, cell, nb, own, other):\n    step = nb - cell\n    side = SIDE[other]\n    own_b = OWN[own]\n    if step == 1:\n        row_end = cell - (cell % w) + w\n        p = fmin(grid, BAD, nb, row_end)\n        if p < 0:\n            p = row_end\n        q = -1\n        i = fmin(grid, side, nb - w, p - w)\n        if i >= 0:\n            q = i + w\n        i = fmin(grid, side, nb + w, p + w)\n        if i >= 0 and (q < 0 or i - w < q):\n            q = i - w\n        if q >= 0:\n            grid[nb:q + 1] = own_b * (q - nb + 1)\n            return 0, q\n        if p < row_end and grid[p] == other:\n            return 1, p - cell\n        grid[nb:p] = own_b * (p - nb)\n        return 0, p - 1\n    if step == -1:\n        row_start = cell - (cell % w)\n        seg = bytes(grid[row_start:cell][::-1])\n        run = fmin(seg, BAD, 0, len(seg))\n        if run < 0:\n            run = len(seg)\n        p = cell - 1 - run\n        q = -1\n        i = fmin(bytes(grid[row_start - w:cell - w][::-1]), side, 0, run)\n        if i >= 0:\n            q = cell - 1 - i\n        i = fmin(bytes(grid[row_start + w:cell + w][::-1]), side, 0, run)\n        if i >= 0 and (q < 0 or cell - 1 - i > q):\n            q = cell - 1 - i\n        if q >= 0:\n            grid[q:cell] = own_b * (cell - q)\n            return 0, q\n        if p >= row_start and grid[p] == other:\n            return 1, cell - p\n        grid[p + 1:cell] = own_b * run\n        return 0, p + 1\n    if step == w:\n        seg = bytes(grid[nb::w])\n        run = fmin(seg, BAD, 0, len(seg))\n        if run < 0:\n            run = len(seg)\n        p = nb + run * w\n        q = -1\n        i = fmin(bytes(grid[nb - 1:nb - 1 + run * w:w]), side, 0, run)\n        if i >= 0:\n            q = nb + i * w\n        i = fmin(bytes(grid[nb + 1:nb + 1 + run * w:w]), side, 0, run)\n        if i >= 0 and (q < 0 or nb + i * w < q):\n            q = nb + i * w\n        if q >= 0:\n            grid[nb:q + w:w] = own_b * ((q - nb) // w + 1)\n            return 0, q\n        if p < len(grid) and grid[p] == other:\n            return 1, (p - cell) // w\n        grid[nb:p:w] = own_b * run\n        return 0, p - w\n    seg = bytes(grid[nb::-w])\n    run = fmin(seg, BAD, 0, len(seg))\n    if run < 0:\n        run = len(seg)\n    p = nb - run * w\n    q = -1\n    i = fmin(bytes(grid[nb - 1::-w]), side, 0, run)\n    if i >= 0:\n        q = nb - i * w\n    i = fmin(bytes(grid[nb + 1::-w]), side, 0, run)\n    if i >= 0 and (q < 0 or nb - i * w > q):\n        q = nb - i * w\n    if q >= 0:\n        grid[q:cell:w] = own_b * ((cell - q) // w)\n        return 0, q\n    if p >= 0 and grid[p] == other:\n        return 1, (cell - p) // w\n    grid[p + w:cell:w] = own_b * run\n    return 0, p + w\n\n\ndef solve_cells(chunk, width, s_off, e_off):\n    pad = b"#" * width\n    grid = bytearray(pad + chunk.translate(TAB_GRID) + pad)\n    start = s_off + width\n    goal = e_off + width\n    grid[start] = 1\n    grid[goal] = 2\n    front_s = [start]\n    front_e = [goal]\n    ns = 1\n    ne = 1\n    ds = 0\n    de = 0\n    w = width\n    jump_cooldown = 0\n    short_streak = 0\n    while True:\n        if ns < ne or (ns == ne and ds <= de):\n            front, own, other, depth, odepth, nf = front_s, 1, 2, ds, de, ns\n            side_s = True\n        else:\n            front, own, other, depth, odepth, nf = front_e, 2, 1, de, ds, ne\n            side_s = False\n        if nf == 1:\n            cell = front[0]\n            d = depth\n            walked = 0\n            prev_step = 0\n            while walked < 256:\n                nb = -1\n                contact = False\n                branch = False\n                x = cell - 1\n                v = grid[x]\n                if v == OPEN or v == other:\n                    nb = x\n                    contact = v == other\n                x = cell + 1\n                v = grid[x]\n                if v == OPEN or v == other:\n                    if nb >= 0:\n                        branch = True\n                    else:\n                        nb = x\n                        contact = v == other\n                x = cell - w\n                v = grid[x]\n                if v == OPEN or v == other:\n                    if nb >= 0:\n                        branch = True\n                    else:\n                        nb = x\n                        contact = v == other\n                x = cell + w\n                v = grid[x]\n                if v == OPEN or v == other:\n                    if nb >= 0:\n                        branch = True\n                    else:\n                        nb = x\n                        contact = v == other\n                if nb < 0:\n                    return -1\n                if branch:\n                    break\n                step = nb - cell\n                if (\n                    not contact\n                    and step == prev_step\n                    and jump_cooldown == 0\n                    and grid[nb + step] == OPEN\n                    and grid[nb + 2 * step] == OPEN\n                ):\n                    kind, val = corridor_jump(grid, w, cell, nb, own, other)\n                    if kind:\n                        return d + val + odepth\n                    jump_len = abs(val - cell)\n                    if step == w or step == -w:\n                        jump_len //= w\n                    d += jump_len\n                    walked += jump_len\n                    cell = val\n                    prev_step = step\n                    if jump_len < 6:\n                        short_streak += 1\n                        if short_streak >= 3:\n                            jump_cooldown = 128\n                            short_streak = 0\n                    else:\n                        short_streak = 0\n                    continue\n                if jump_cooldown:\n                    jump_cooldown -= 1\n                prev_step = step\n                d += 1\n                walked += 1\n                if contact:\n                    return d + odepth\n                grid[nb] = own\n                cell = nb\n            else:\n                if side_s:\n                    front_s, ds = [cell], d\n                else:\n                    front_e, de = [cell], d\n                continue\n            front = [cell]\n            depth = d\n        nxt = []\n        append = nxt.append\n        nd = depth + 1\n        for cell in front:\n            nb = cell - 1\n            v = grid[nb]\n            if v == OPEN:\n                grid[nb] = own\n                append(nb)\n            elif v == other:\n                return nd + odepth\n            nb = cell + 1\n            v = grid[nb]\n            if v == OPEN:\n                grid[nb] = own\n                append(nb)\n            elif v == other:\n                return nd + odepth\n            nb = cell - w\n            v = grid[nb]\n            if v == OPEN:\n                grid[nb] = own\n                append(nb)\n            elif v == other:\n                return nd + odepth\n            nb = cell + w\n            v = grid[nb]\n            if v == OPEN:\n                grid[nb] = own\n                append(nb)\n            elif v == other:\n                return nd + odepth\n        if not nxt:\n            return -1\n        if side_s:\n            front_s, ds, ns = nxt, nd, len(nxt)\n        else:\n            front_e, de, ne = nxt, nd, len(nxt)'

_M = 'def monotone(bits, width, r_s, c_s, r_e, c_e):\n    dr = abs(r_e - r_s)\n    dc = abs(c_e - c_s)\n    dp = 1\n    if dr <= dc:\n        lo = c_s if c_s < c_e else c_e\n        w = dc + 1\n        rev = c_e > c_s\n        pos = r_s * width + lo\n        step = width if r_e >= r_s else -width\n        for _ in range(dr + 1):\n            seg = bits[pos:pos + w]\n            m = int(seg[::-1], 2) if rev else int(seg, 2)\n            x = dp & m\n            if not x:\n                return None\n            dp = (((m + x) ^ m) & m) | x\n            pos += step\n        return dr + dc if (dp >> dc) & 1 else None\n    lo = r_s if r_s < r_e else r_e\n    w = dr + 1\n    rev = r_e > r_s\n    pos = lo * width + c_s\n    step = 1 if c_e >= c_s else -1\n    span = w * width\n    for _ in range(dc + 1):\n        seg = bits[pos:pos + span:width]\n        m = int(seg[::-1], 2) if rev else int(seg, 2)\n        x = dp & m\n        if not x:\n            return None\n        dp = (((m + x) ^ m) & m) | x\n        pos += step\n    return dr + dc if (dp >> dr) & 1 else None'

_F = 'def solve_bits_full(open_mask, width, size, s_off, e_off):\n    f_s = 1 << (size - 1 - s_off)\n    f_e = 1 << (size - 1 - e_off)\n    rem = open_mask ^ f_s ^ f_e\n    d = 0\n    w = width\n    while True:\n        raw = f_s | (f_s << 1) | (f_s >> 1) | (f_s << w) | (f_s >> w)\n        if raw & f_e:\n            return 2 * d + 1\n        f_s = raw & rem\n        if not f_s:\n            return -1\n        rem ^= f_s\n        raw = f_e | (f_e << 1) | (f_e >> 1) | (f_e << w) | (f_e >> w)\n        if raw & f_s:\n            return 2 * d + 2\n        f_e = raw & rem\n        if not f_e:\n            return -1\n        rem ^= f_e\n        d += 1'


def _load(var, name):
    fn = globals().get(name)
    if fn is None:
        exec(globals()[var], globals())
        fn = globals()[name]
    return fn


def solve_batch(data):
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
                ans = _load("_F", "solve_bits_full")(open_mask, width, size, s_off, e_off)
            else:
                ans = _load("_C", "solve_cells")(chunk, width, s_off, e_off)
            append(str(ans))
            continue
        ans = None
        tried = bits.count(b"1", 0, 512) > 333
        if tried:
            ans = _load("_M", "monotone")(bits, width, r_s, c_s, r_e, c_e)
            if ans is not None:
                append(str(ans))
                continue
        board = boards(chunk, bits, width, r_s, r_e, s_off, e_off, size)
        verts = board[8]
        if not tried and verts * 20 > size * 13:
            ans = _load("_M", "monotone")(bits, width, r_s, c_s, r_e, c_e)
        if ans is None:
            if (
                verts * 25 > size * 13
                or board[9] * 100 > verts
                or (board[10] * 5 < board[11] * 8 and board[11] * 5 < board[10] * 8)
            ):
                ans = solve_bits(board)
            else:
                ans = _load("_C", "solve_cells")(chunk, width, s_off, e_off)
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
