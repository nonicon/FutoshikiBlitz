"""FutoshikiBlitz - a fast Futoshiki solver.

Reads one batch of Futoshiki puzzles from the single ``.in`` file in the
input directory (``MAKEFUN_INPUT_DIR`` or ``/input``) and writes the solved
grids to the matching ``.out`` file in the output directory
(``MAKEFUN_OUTPUT_DIR`` or ``/output``).  When no input file is present it
falls back to standard input / standard output for local checks.

Method: every cell keeps a bitmask of its possible values.  A work queue
propagates three rules to a fixed point - a cell reduced to one value
removes that value from its row and column, an inequality ``a < b`` trims
``a`` below the largest value left for ``b`` and ``b`` above the smallest
value left for ``a``, and a value that fits in only one cell of a row or
column is placed there (hidden single).  Search branches on the cell with
the fewest remaining values (most constrained first), copying the small
mask list for each guess.  Standard library only.
"""

import os
import sys

# Bit masks for values strictly below and above bit k (k from 0 to 8).
BELOW = [(1 << k) - 1 for k in range(9)]
ABOVE = [0x1FF ^ ((1 << (k + 1)) - 1) for k in range(9)]

# Per-size tables, built once and reused across the batch: row/column peers
# of each cell and the row/column units (for hidden singles).
_TABLES = {}


def tables(n):
    """Return (peers, units) for an n by n grid, cached by size."""
    tab = _TABLES.get(n)
    if tab is None:
        peers = []
        for r in range(n):
            for c in range(n):
                ps = [r * n + cc for cc in range(n) if cc != c]
                ps += [rr * n + c for rr in range(n) if rr != r]
                peers.append(tuple(ps))
        units = []
        for r in range(n):
            units.append(tuple(r * n + c for c in range(n)))
        for c in range(n):
            units.append(tuple(r * n + c for r in range(n)))
        tab = (tuple(peers), tuple(units))
        _TABLES[n] = tab
    return tab


def propagate(dom, stack, peers, units, smaller_of, larger_of, full):
    """Propagate constraints in place; return False on contradiction.

    ``dom`` is the list of value masks, ``stack`` holds the cells whose
    mask just shrank (all cells at the start).  ``smaller_of[i]`` lists the
    cells that must be greater than cell i, ``larger_of[i]`` the cells that
    must be smaller than cell i.
    """
    inqueue = bytearray(len(dom))
    for i in stack:
        inqueue[i] = 1
    while True:
        while stack:
            i = stack.pop()
            inqueue[i] = 0
            mask = dom[i]
            if mask == 0:
                return False
            if mask & (mask - 1) == 0:
                # Single value: remove it from the whole row and column.
                for p in peers[i]:
                    pm = dom[p]
                    if pm & mask:
                        pm &= ~mask
                        if pm == 0:
                            return False
                        dom[p] = pm
                        if not inqueue[p]:
                            inqueue[p] = 1
                            stack.append(p)
            # Inequalities: i < j forces j above min(i); j < i forces
            # j below max(i).  Bounds travel through empty cells, which is
            # what makes chains of inequalities prune so hard.
            low = (mask & -mask).bit_length() - 1
            keep_above = ABOVE[low] & full
            for j in smaller_of[i]:
                jm = dom[j]
                nj = jm & keep_above
                if nj != jm:
                    if nj == 0:
                        return False
                    dom[j] = nj
                    if not inqueue[j]:
                        inqueue[j] = 1
                        stack.append(j)
            high = mask.bit_length() - 1
            keep_below = BELOW[high]
            for j in larger_of[i]:
                jm = dom[j]
                nj = jm & keep_below
                if nj != jm:
                    if nj == 0:
                        return False
                    dom[j] = nj
                    if not inqueue[j]:
                        inqueue[j] = 1
                        stack.append(j)
        # Hidden singles: a value that fits in exactly one cell of a row
        # or column must go there.  One scan; any placement restarts the
        # queue, and the scan repeats until nothing is placed.
        placed = False
        for unit in units:
            # seen/twice are bitsets over values: a value in seen but not
            # twice fits in exactly one cell of this unit.
            seen = 0
            twice = 0
            for i in unit:
                m = dom[i]
                twice |= seen & m
                seen |= m
            if seen != full:
                return False  # some value has nowhere to go in this unit
            singles = seen & ~twice
            while singles:
                bit = singles & -singles
                singles ^= bit
                for i in unit:
                    if dom[i] & bit:
                        break
                if dom[i] != bit:
                    dom[i] = bit
                    placed = True
                    if not inqueue[i]:
                        inqueue[i] = 1
                        stack.append(i)
        if not placed:
            return True


def search(dom, peers, units, smaller_of, larger_of, full, degree):
    """Return a solved mask list, or None if this branch is impossible."""
    # Branch on the most constrained cell: fewest values, then the most
    # inequality neighbours as a tie-break.
    best = -1
    best_count = 10
    best_degree = -1
    for i, mask in enumerate(dom):
        count = mask.bit_count()
        if 1 < count < best_count or (
            count == best_count and degree[i] > best_degree
        ):
            best = i
            best_count = count
            best_degree = degree[i]
            if count == 2 and degree[i] >= 4:
                break
    if best < 0:
        return dom  # every cell is decided
    mask = dom[best]
    while mask:
        bit = mask & -mask
        mask ^= bit
        child = dom[:]
        child[best] = bit
        if propagate(child, [best], peers, units, smaller_of, larger_of, full):
            solved = search(
                child, peers, units, smaller_of, larger_of, full, degree
            )
            if solved is not None:
                return solved
    return None


def solve_puzzle(n, givens, inequalities):
    """Solve one puzzle; return the list of cell values, row by row."""
    peers, units = tables(n)
    full = (1 << n) - 1
    dom = [full] * (n * n)
    for i, value in enumerate(givens):
        if value:
            dom[i] = 1 << (value - 1)
    smaller_of = [[] for _ in range(n * n)]
    larger_of = [[] for _ in range(n * n)]
    degree = [0] * (n * n)
    for a, b in inequalities:
        smaller_of[a].append(b)
        larger_of[b].append(a)
        degree[a] += 1
        degree[b] += 1
    if not propagate(
        dom, list(range(n * n)), peers, units, smaller_of, larger_of, full
    ):
        raise ValueError("puzzle has no solution")
    solved = search(dom, peers, units, smaller_of, larger_of, full, degree)
    if solved is None:
        raise ValueError("puzzle has no solution")
    return [mask.bit_length() for mask in solved]


def solve_batch(data):
    """Solve a whole input batch (bytes) and return the output text."""
    nums = list(map(int, data.split()))
    pos = 0
    total = nums[pos]
    pos += 1
    lines = []
    for _ in range(total):
        n = nums[pos]
        k = nums[pos + 1]
        pos += 2
        cells = n * n
        givens = nums[pos:pos + cells]
        pos += cells
        inequalities = []
        for _ in range(k):
            r1, c1, r2, c2 = nums[pos:pos + 4]
            pos += 4
            inequalities.append((r1 * n + c1, r2 * n + c2))
        values = solve_puzzle(n, givens, inequalities)
        for r in range(n):
            lines.append(" ".join(map(str, values[r * n:(r + 1) * n])))
    return "\n".join(lines) + "\n"


def main():
    input_dir = os.environ.get("MAKEFUN_INPUT_DIR") or "/input"
    output_dir = os.environ.get("MAKEFUN_OUTPUT_DIR") or "/output"
    name = None
    try:
        for entry in sorted(os.listdir(input_dir)):
            if entry.endswith(".in"):
                name = entry
                break
    except OSError:
        name = None
    if name is None:
        # Local check only: no input file mounted, use stdin/stdout.
        sys.stdout.write(solve_batch(sys.stdin.buffer.read()))
        return
    with open(os.path.join(input_dir, name), "rb") as handle:
        result = solve_batch(handle.read())
    os.makedirs(output_dir, exist_ok=True)
    out_name = name[:-3] + ".out"
    with open(os.path.join(output_dir, out_name), "w") as handle:
        handle.write(result)


if __name__ == "__main__":
    main()
