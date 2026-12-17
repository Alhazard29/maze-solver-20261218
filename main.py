"""Fastest maze shortest-path solver.

Bidirectional level BFS expanding the smaller frontier, on a flat
wall-padded grid (no wrap, no bounds checks in the inner loop).

Cell state is a single list of ints:
    0          unvisited open cell
    3          wall (including the padding border)
    d + 10     visited from S at distance d
    -(d + 10)  visited from E at distance d
so one list access per neighbour both tests visited-ness and, on a
meeting with the other side, gives that side's distance.  When a level
first touches the other side's visited set, the best meeting in that
level is optimal: any path not detected by then is longer than
dist_new + dist_other, which bounds every meeting candidate.

Frontier representation adapts to its size:
  * size 1: walk the corridor directly, no list churn per step
    (long serpentine / perfect-maze corridors);
  * small: one flat list of cell indices, four neighbour checks;
  * large: four lists grouped by the direction each cell was reached
    from, so the parent neighbour is never re-checked (three checks
    per cell; open grids, rooms, lattices).

If the maze is mostly open and both frontiers grow large quickly
(open grids, rooms, lattices, light random walls), the search
switches to a bitset BFS: the whole frontier is one big int and each
level is a few C-speed shifts/ands.  The switch is capped (levels
bounded near the Manhattan distance, abort on a long tiny-frontier
stretch), and on abort the bidirectional search simply resumes, so
corridor/perfect/dense mazes never pay for it.
"""

import os

# Byte translation for building the padded grid: '#' -> 3 (wall),
# everything else ('.', 'S', 'E') -> 0 (open).
_TABLE = bytes(3 if i == 35 else 0 for i in range(256))

_INF = 1 << 62
_DIR_MIN = 48    # flat frontier larger than this expands into direction lists
_FLAT_MAX = 16   # direction frontier at most this flattens back to one list

# Bitset-switch gates (see module docstring).
_BITSET_MIN_CELLS = 8000
_BITSET_MIN_MANHATTAN = 64
_BITSET_MAX_MANHATTAN = 1600
_BITSET_MAX_WALL_PCT = 30
_BITSET_FRONTIER = 192
_BITSET_CAP_EXTRA = 256

# Byte translation for the bitset open mask: '#' -> 0, else 1.
_OPEN_TABLE = bytes(0 if i == 35 else 1 for i in range(256))


def _build_masks(block=8192):
    """Masks to pack bits spaced 8 apart (one byte per cell) into
    consecutive bits, block by block.  Stage with group g: shift the
    next group down beside the previous one and keep g one-bits in
    every 8g bits."""
    masks = []
    g = 2
    shift = 7
    while g <= block:
        if g == 2:
            pat = bytes([0x03, 0])
        elif g == 4:
            pat = bytes([0x0F, 0, 0, 0])
        else:
            pat = b"\xff" * (g // 8) + b"\x00" * (7 * g // 8)
        reps = (block + len(pat) - 1) // len(pat)
        masks.append((shift, int.from_bytes((pat * reps)[:block], "little")))
        g *= 2
        shift *= 2
    return masks


_MASKS = _build_masks()


def _bitset_solve(maze, rows, cols, sr, sc, er, ec, cap):
    """Bitset BFS from S.  Return the distance, -1 if unreachable, or
    None if the level cap / tiny-frontier abort fires (caller then
    resumes the bidirectional search)."""
    sb = ((cols + 2 + 63) // 64) * 64  # padded row stride in bits
    stride = cols + 1
    pad = b"\x00" * (sb - cols - 1)
    parts = [b"\x00" * sb]
    pos = 0
    for _ in range(rows):
        parts.append(b"\x00" + maze[pos:pos + cols].translate(_OPEN_TABLE) + pad)
        pos += stride
    parts.append(b"\x00" * sb)
    data = b"".join(parts)
    packed = []
    for off in range(0, len(data), 8192):
        chunk = data[off:off + 8192]
        x = int.from_bytes(chunk, "little")
        for shift, mask in _MASKS:
            x = (x | (x >> shift)) & mask
        packed.append(x.to_bytes((len(chunk) + 7) // 8, "little"))
    open_mask = int.from_bytes(b"".join(packed), "little")

    frontier = 1 << ((sr + 1) * sb + sc + 1)
    goal = 1 << ((er + 1) * sb + ec + 1)
    unvisited = open_mask ^ frontier
    tiny_streak = 0
    for dist in range(1, cap + 1):
        frontier = ((frontier << 1) | (frontier >> 1)
                    | (frontier << sb) | (frontier >> sb)) & unvisited
        if not frontier:
            return -1
        if frontier & goal:
            return dist
        unvisited ^= frontier
        if dist & 31 == 0:
            # A long stretch of tiny frontier means a corridor: the
            # bidirectional search handles those far better.
            if frontier.bit_count() <= 6:
                tiny_streak += 1
                if tiny_streak >= 3:
                    return None
            else:
                tiny_streak = 0
    return None


def solve_maze(maze):
    """Return fewest 4-directional moves S->E in one maze, or -1."""
    nl = maze.find(b"\n")
    if nl < 0:
        cols = len(maze)
        rows = 1
    else:
        cols = nl
        rows = (len(maze) + 1) // (cols + 1)
    w = cols + 2
    stride = cols + 1

    # Padded grid, initially all wall; fill each row's interior.
    grid = bytearray(b"\x03") * (w * (rows + 2))
    pos = 0
    dest = w + 1
    table = _TABLE
    for _ in range(rows):
        grid[dest:dest + cols] = maze[pos:pos + cols].translate(table)
        pos += stride
        dest += w
    st = list(grid)

    sr, sc = divmod(maze.find(b"S"), stride)
    er, ec = divmod(maze.find(b"E"), stride)
    start = (sr + 1) * w + sc + 1
    goal = (er + 1) * w + ec + 1
    st[start] = 10
    st[goal] = -10

    front_f = [start]
    front_b = [goal]
    size_f = 1
    size_b = 1
    dir_f = False
    dir_b = False
    dist_f = 0
    dist_b = 0

    cells = rows * cols
    manhattan = abs(sr - er) + abs(sc - ec)
    bitset_ok = (
        cells >= _BITSET_MIN_CELLS
        and _BITSET_MIN_MANHATTAN <= manhattan <= _BITSET_MAX_MANHATTAN
        and maze.count(b"#") * 100 <= cells * _BITSET_MAX_WALL_PCT
    )
    frontier_thresh = min(_BITSET_FRONTIER, max(32, int(cells ** 0.5 * 0.34)))
    depth_limit = max(192, manhattan // 2)
    bitset_tried = False

    while size_f and size_b:
        if (bitset_ok and not bitset_tried
                and size_f + size_b >= frontier_thresh
                and dist_f + dist_b <= depth_limit):
            bitset_tried = True
            ans = _bitset_solve(maze, rows, cols, sr, sc, er, ec,
                                manhattan + _BITSET_CAP_EXTRA)
            if ans is not None:
                return ans
        if size_f <= size_b:
            if size_f == 1:
                idx = front_f[0] if not dir_f else (front_f[0] or front_f[1] or front_f[2] or front_f[3])[0]
                d = dist_f
                while True:
                    nxt = -1
                    cnt = 0
                    best = _INF
                    n = idx - w
                    s = st[n]
                    if s == 0:
                        cnt += 1
                        nxt = n
                    elif s < 0:
                        cand = d + 1 - s - 10
                        if cand < best:
                            best = cand
                    n = idx + w
                    s = st[n]
                    if s == 0:
                        cnt += 1
                        nxt = n
                    elif s < 0:
                        cand = d + 1 - s - 10
                        if cand < best:
                            best = cand
                    n = idx - 1
                    s = st[n]
                    if s == 0:
                        cnt += 1
                        nxt = n
                    elif s < 0:
                        cand = d + 1 - s - 10
                        if cand < best:
                            best = cand
                    n = idx + 1
                    s = st[n]
                    if s == 0:
                        cnt += 1
                        nxt = n
                    elif s < 0:
                        cand = d + 1 - s - 10
                        if cand < best:
                            best = cand
                    if best != _INF:
                        return best
                    if cnt == 0:
                        return -1
                    if cnt > 1:
                        break
                    d += 1
                    st[nxt] = d + 10
                    idx = nxt
                front_f = [idx]
                dir_f = False
                dist_f = d
            if dir_f and size_f <= _FLAT_MAX:
                front_f = front_f[0] + front_f[1] + front_f[2] + front_f[3]
                dir_f = False
            dist_f += 1
            code = dist_f + 10
            if dir_f:
                nf0 = []; nf1 = []; nf2 = []; nf3 = []
                a0 = nf0.append; a1 = nf1.append; a2 = nf2.append; a3 = nf3.append
                best = _INF
                for idx in front_f[0]:
                    n = idx - w
                    s = st[n]
                    if s == 0:
                        st[n] = code
                        a0(n)
                    elif s < 0:
                        cand = dist_f - s - 10
                        if cand < best:
                            best = cand
                    n = idx - 1
                    s = st[n]
                    if s == 0:
                        st[n] = code
                        a2(n)
                    elif s < 0:
                        cand = dist_f - s - 10
                        if cand < best:
                            best = cand
                    n = idx + 1
                    s = st[n]
                    if s == 0:
                        st[n] = code
                        a3(n)
                    elif s < 0:
                        cand = dist_f - s - 10
                        if cand < best:
                            best = cand
                for idx in front_f[1]:
                    n = idx + w
                    s = st[n]
                    if s == 0:
                        st[n] = code
                        a1(n)
                    elif s < 0:
                        cand = dist_f - s - 10
                        if cand < best:
                            best = cand
                    n = idx - 1
                    s = st[n]
                    if s == 0:
                        st[n] = code
                        a2(n)
                    elif s < 0:
                        cand = dist_f - s - 10
                        if cand < best:
                            best = cand
                    n = idx + 1
                    s = st[n]
                    if s == 0:
                        st[n] = code
                        a3(n)
                    elif s < 0:
                        cand = dist_f - s - 10
                        if cand < best:
                            best = cand
                for idx in front_f[2]:
                    n = idx - w
                    s = st[n]
                    if s == 0:
                        st[n] = code
                        a0(n)
                    elif s < 0:
                        cand = dist_f - s - 10
                        if cand < best:
                            best = cand
                    n = idx + w
                    s = st[n]
                    if s == 0:
                        st[n] = code
                        a1(n)
                    elif s < 0:
                        cand = dist_f - s - 10
                        if cand < best:
                            best = cand
                    n = idx - 1
                    s = st[n]
                    if s == 0:
                        st[n] = code
                        a2(n)
                    elif s < 0:
                        cand = dist_f - s - 10
                        if cand < best:
                            best = cand
                for idx in front_f[3]:
                    n = idx - w
                    s = st[n]
                    if s == 0:
                        st[n] = code
                        a0(n)
                    elif s < 0:
                        cand = dist_f - s - 10
                        if cand < best:
                            best = cand
                    n = idx + w
                    s = st[n]
                    if s == 0:
                        st[n] = code
                        a1(n)
                    elif s < 0:
                        cand = dist_f - s - 10
                        if cand < best:
                            best = cand
                    n = idx + 1
                    s = st[n]
                    if s == 0:
                        st[n] = code
                        a3(n)
                    elif s < 0:
                        cand = dist_f - s - 10
                        if cand < best:
                            best = cand
                if best != _INF:
                    return best
                front_f = (nf0, nf1, nf2, nf3)
                size_f = len(nf0) + len(nf1) + len(nf2) + len(nf3)
            elif size_f > _DIR_MIN:
                nf0 = []; nf1 = []; nf2 = []; nf3 = []
                a0 = nf0.append; a1 = nf1.append; a2 = nf2.append; a3 = nf3.append
                best = _INF
                for idx in front_f:
                    n = idx - w
                    s = st[n]
                    if s == 0:
                        st[n] = code
                        a0(n)
                    elif s < 0:
                        cand = dist_f - s - 10
                        if cand < best:
                            best = cand
                    n = idx + w
                    s = st[n]
                    if s == 0:
                        st[n] = code
                        a1(n)
                    elif s < 0:
                        cand = dist_f - s - 10
                        if cand < best:
                            best = cand
                    n = idx - 1
                    s = st[n]
                    if s == 0:
                        st[n] = code
                        a2(n)
                    elif s < 0:
                        cand = dist_f - s - 10
                        if cand < best:
                            best = cand
                    n = idx + 1
                    s = st[n]
                    if s == 0:
                        st[n] = code
                        a3(n)
                    elif s < 0:
                        cand = dist_f - s - 10
                        if cand < best:
                            best = cand
                if best != _INF:
                    return best
                front_f = (nf0, nf1, nf2, nf3)
                dir_f = True
                size_f = len(nf0) + len(nf1) + len(nf2) + len(nf3)
            else:
                nxt = []
                append = nxt.append
                best = _INF
                for idx in front_f:
                    n = idx - w
                    s = st[n]
                    if s == 0:
                        st[n] = code
                        append(n)
                    elif s < 0:
                        cand = dist_f - s - 10
                        if cand < best:
                            best = cand
                    n = idx + w
                    s = st[n]
                    if s == 0:
                        st[n] = code
                        append(n)
                    elif s < 0:
                        cand = dist_f - s - 10
                        if cand < best:
                            best = cand
                    n = idx - 1
                    s = st[n]
                    if s == 0:
                        st[n] = code
                        append(n)
                    elif s < 0:
                        cand = dist_f - s - 10
                        if cand < best:
                            best = cand
                    n = idx + 1
                    s = st[n]
                    if s == 0:
                        st[n] = code
                        append(n)
                    elif s < 0:
                        cand = dist_f - s - 10
                        if cand < best:
                            best = cand
                if best != _INF:
                    return best
                front_f = nxt
                size_f = len(nxt)
        else:
            if size_b == 1:
                idx = front_b[0] if not dir_b else (front_b[0] or front_b[1] or front_b[2] or front_b[3])[0]
                d = dist_b
                while True:
                    nxt = -1
                    cnt = 0
                    best = _INF
                    n = idx - w
                    s = st[n]
                    if s == 0:
                        cnt += 1
                        nxt = n
                    elif s >= 10:
                        cand = d + 1 + s - 10
                        if cand < best:
                            best = cand
                    n = idx + w
                    s = st[n]
                    if s == 0:
                        cnt += 1
                        nxt = n
                    elif s >= 10:
                        cand = d + 1 + s - 10
                        if cand < best:
                            best = cand
                    n = idx - 1
                    s = st[n]
                    if s == 0:
                        cnt += 1
                        nxt = n
                    elif s >= 10:
                        cand = d + 1 + s - 10
                        if cand < best:
                            best = cand
                    n = idx + 1
                    s = st[n]
                    if s == 0:
                        cnt += 1
                        nxt = n
                    elif s >= 10:
                        cand = d + 1 + s - 10
                        if cand < best:
                            best = cand
                    if best != _INF:
                        return best
                    if cnt == 0:
                        return -1
                    if cnt > 1:
                        break
                    d += 1
                    st[nxt] = -(d + 10)
                    idx = nxt
                front_b = [idx]
                dir_b = False
                dist_b = d
            if dir_b and size_b <= _FLAT_MAX:
                front_b = front_b[0] + front_b[1] + front_b[2] + front_b[3]
                dir_b = False
            dist_b += 1
            code = -(dist_b + 10)
            if dir_b:
                nf0 = []; nf1 = []; nf2 = []; nf3 = []
                a0 = nf0.append; a1 = nf1.append; a2 = nf2.append; a3 = nf3.append
                best = _INF
                for idx in front_b[0]:
                    n = idx - w
                    s = st[n]
                    if s == 0:
                        st[n] = code
                        a0(n)
                    elif s >= 10:
                        cand = dist_b + s - 10
                        if cand < best:
                            best = cand
                    n = idx - 1
                    s = st[n]
                    if s == 0:
                        st[n] = code
                        a2(n)
                    elif s >= 10:
                        cand = dist_b + s - 10
                        if cand < best:
                            best = cand
                    n = idx + 1
                    s = st[n]
                    if s == 0:
                        st[n] = code
                        a3(n)
                    elif s >= 10:
                        cand = dist_b + s - 10
                        if cand < best:
                            best = cand
                for idx in front_b[1]:
                    n = idx + w
                    s = st[n]
                    if s == 0:
                        st[n] = code
                        a1(n)
                    elif s >= 10:
                        cand = dist_b + s - 10
                        if cand < best:
                            best = cand
                    n = idx - 1
                    s = st[n]
                    if s == 0:
                        st[n] = code
                        a2(n)
                    elif s >= 10:
                        cand = dist_b + s - 10
                        if cand < best:
                            best = cand
                    n = idx + 1
                    s = st[n]
                    if s == 0:
                        st[n] = code
                        a3(n)
                    elif s >= 10:
                        cand = dist_b + s - 10
                        if cand < best:
                            best = cand
                for idx in front_b[2]:
                    n = idx - w
                    s = st[n]
                    if s == 0:
                        st[n] = code
                        a0(n)
                    elif s >= 10:
                        cand = dist_b + s - 10
                        if cand < best:
                            best = cand
                    n = idx + w
                    s = st[n]
                    if s == 0:
                        st[n] = code
                        a1(n)
                    elif s >= 10:
                        cand = dist_b + s - 10
                        if cand < best:
                            best = cand
                    n = idx - 1
                    s = st[n]
                    if s == 0:
                        st[n] = code
                        a2(n)
                    elif s >= 10:
                        cand = dist_b + s - 10
                        if cand < best:
                            best = cand
                for idx in front_b[3]:
                    n = idx - w
                    s = st[n]
                    if s == 0:
                        st[n] = code
                        a0(n)
                    elif s >= 10:
                        cand = dist_b + s - 10
                        if cand < best:
                            best = cand
                    n = idx + w
                    s = st[n]
                    if s == 0:
                        st[n] = code
                        a1(n)
                    elif s >= 10:
                        cand = dist_b + s - 10
                        if cand < best:
                            best = cand
                    n = idx + 1
                    s = st[n]
                    if s == 0:
                        st[n] = code
                        a3(n)
                    elif s >= 10:
                        cand = dist_b + s - 10
                        if cand < best:
                            best = cand
                if best != _INF:
                    return best
                front_b = (nf0, nf1, nf2, nf3)
                size_b = len(nf0) + len(nf1) + len(nf2) + len(nf3)
            elif size_b > _DIR_MIN:
                nf0 = []; nf1 = []; nf2 = []; nf3 = []
                a0 = nf0.append; a1 = nf1.append; a2 = nf2.append; a3 = nf3.append
                best = _INF
                for idx in front_b:
                    n = idx - w
                    s = st[n]
                    if s == 0:
                        st[n] = code
                        a0(n)
                    elif s >= 10:
                        cand = dist_b + s - 10
                        if cand < best:
                            best = cand
                    n = idx + w
                    s = st[n]
                    if s == 0:
                        st[n] = code
                        a1(n)
                    elif s >= 10:
                        cand = dist_b + s - 10
                        if cand < best:
                            best = cand
                    n = idx - 1
                    s = st[n]
                    if s == 0:
                        st[n] = code
                        a2(n)
                    elif s >= 10:
                        cand = dist_b + s - 10
                        if cand < best:
                            best = cand
                    n = idx + 1
                    s = st[n]
                    if s == 0:
                        st[n] = code
                        a3(n)
                    elif s >= 10:
                        cand = dist_b + s - 10
                        if cand < best:
                            best = cand
                if best != _INF:
                    return best
                front_b = (nf0, nf1, nf2, nf3)
                dir_b = True
                size_b = len(nf0) + len(nf1) + len(nf2) + len(nf3)
            else:
                nxt = []
                append = nxt.append
                best = _INF
                for idx in front_b:
                    n = idx - w
                    s = st[n]
                    if s == 0:
                        st[n] = code
                        append(n)
                    elif s >= 10:
                        cand = dist_b + s - 10
                        if cand < best:
                            best = cand
                    n = idx + w
                    s = st[n]
                    if s == 0:
                        st[n] = code
                        append(n)
                    elif s >= 10:
                        cand = dist_b + s - 10
                        if cand < best:
                            best = cand
                    n = idx - 1
                    s = st[n]
                    if s == 0:
                        st[n] = code
                        append(n)
                    elif s >= 10:
                        cand = dist_b + s - 10
                        if cand < best:
                            best = cand
                    n = idx + 1
                    s = st[n]
                    if s == 0:
                        st[n] = code
                        append(n)
                    elif s >= 10:
                        cand = dist_b + s - 10
                        if cand < best:
                            best = cand
                if best != _INF:
                    return best
                front_b = nxt
                size_b = len(nxt)
    return -1


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR") or "/input"
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR") or "/output"
    names = sorted(os.listdir(in_dir))
    name = None
    for cand in names:
        if cand.endswith(".in"):
            name = cand
            break
    if name is None:
        name = names[0]
    with open(os.path.join(in_dir, name), "rb") as fh:
        data = fh.read()
    if data.endswith(b"\n"):
        data = data[:-1]
    answers = [str(solve_maze(maze)) for maze in data.split(b"\n\n")]
    os.makedirs(out_dir, exist_ok=True)
    stem = name[:-3] if name.endswith(".in") else name
    out_path = os.path.join(out_dir, stem + ".out")
    with open(out_path, "w", encoding="ascii", newline="\n") as fh:
        fh.write("\n".join(answers) + "\n")
    os.chmod(out_path, 0o644)


if __name__ == "__main__":
    main()
