"""Fastest exact solver for 64-Maze Blitz.

Reads the batch of mazes from /input/<id>.in and writes one answer per
maze to /output/<id>.out: the fewest steps from S to E, or -1.

Method: bidirectional breadth-first search over a flat grid padded with
walls, so a step is one index addition and no bounds check is ever
needed. One level at a time is expanded from the side with the smaller
frontier, inlined so there is no call per level; a meeting of the two
searches gives a candidate answer, and the search stops once the depths
already expanded prove no shorter path can still be undiscovered, or
as soon as one side's component is fully explored, which proves there
is no path. Each cell is visited at most once from each side, so the
answer is exact.

Deterministic, standard library only: no network, no clock. The input
and output directories default to /input and /output and may be pointed
elsewhere with MAKEFUN_INPUT_DIR and MAKEFUN_OUTPUT_DIR for local tests.
"""

import os

WALL = 35  # ord('#')


def solve_maze(grid, rows, cols, start, goal):
    """Fewest steps from start to goal on the padded grid, or -1."""
    width = cols + 2
    size = (rows + 2) * width
    dist_s = [-1] * size
    dist_e = [-1] * size
    dist_s[start] = 0
    dist_e[goal] = 0
    queue_s = [start]
    queue_e = [goal]
    append_s = queue_s.append
    append_e = queue_e.append
    steps = (-1, 1, -width, width)
    head_s = 0
    head_e = 0
    depth_s = -1
    depth_e = -1
    best = None
    while head_s < len(queue_s) and head_e < len(queue_e):
        if best is not None and best <= depth_s + depth_e + 2:
            break
        if len(queue_s) - head_s <= len(queue_e) - head_e:
            end = len(queue_s)
            depth = dist_s[queue_s[head_s]]
            nxt_depth = depth + 1
            while head_s < end:
                cell = queue_s[head_s]
                head_s += 1
                for step in steps:
                    nxt = cell + step
                    if grid[nxt] == WALL or dist_s[nxt] >= 0:
                        continue
                    other = dist_e[nxt]
                    if other >= 0:
                        cand = nxt_depth + other
                        if best is None or cand < best:
                            best = cand
                    dist_s[nxt] = nxt_depth
                    append_s(nxt)
            depth_s = depth
        else:
            end = len(queue_e)
            depth = dist_e[queue_e[head_e]]
            nxt_depth = depth + 1
            while head_e < end:
                cell = queue_e[head_e]
                head_e += 1
                for step in steps:
                    nxt = cell + step
                    if grid[nxt] == WALL or dist_e[nxt] >= 0:
                        continue
                    other = dist_s[nxt]
                    if other >= 0:
                        cand = nxt_depth + other
                        if best is None or cand < best:
                            best = cand
                    dist_e[nxt] = nxt_depth
                    append_e(nxt)
            depth_e = depth
    return -1 if best is None else best


def solve_batch(data):
    """Parse the whole input batch and return the answer lines."""
    lines = data.split(b"\n")
    pos = 0
    total = int(lines[pos])
    pos += 1
    answers = []
    for _ in range(total):
        parts = lines[pos].split(b" ")
        pos += 1
        rows = int(parts[0])
        cols = int(parts[1])
        width = cols + 2
        padded = [b"#" * width]
        start = -1
        goal = -1
        for r in range(rows):
            row = lines[pos]
            pos += 1
            padded.append(b"#" + row + b"#")
            col_s = row.find(b"S")
            if col_s >= 0:
                start = (r + 1) * width + col_s + 1
            col_e = row.find(b"E")
            if col_e >= 0:
                goal = (r + 1) * width + col_e + 1
        padded.append(b"#" * width)
        grid = b"".join(padded)
        answers.append(str(solve_maze(grid, rows, cols, start, goal)))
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
