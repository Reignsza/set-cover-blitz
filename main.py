#!/usr/bin/env python3
"""Exact minimum set cover solver (v2).

Input (whitespace-separated integers on stdin):
    T
    For each of the T cases:
        U M
        M lines, each: k i1 i2 ... ik     (0-based element indices)

Output: one line per case, the minimum number of sets whose union is
{0, ..., U-1}, or -1 if the sets cannot cover the universe.

Constraints targeted: T <= 64, U <= 40, M <= 64.  Standard library only.

Method (exact; heuristics only supply an initial upper bound):
  * Bitmask representation (Python ints).
  * Safe reductions to a fixed point: duplicate/empty removal, forced
    sets (element with one coverer), redundant elements (coverers[a]
    subset of coverers[b] makes b redundant), dominated sets (only
    maximal sets kept).  Equal-size / equal-frequency fast paths skip
    the quadratic checks when they cannot fire.
  * Split into connected components; solve each independently.
  * Root lower bounds: counting, top-gains (sum of the largest set
    sizes), greedy packing in two orders, and a cheap dual-ascent
    fractional packing bound (a few element orders) when the instance
    is heterogeneous.  (Dual-ascent weights inside the search were
    tested and rejected: they barely reduced nodes and cost more
    per node than they saved; the top-gains bound below dominates
    the uniform dual bound that matters on dense instances.)
  * Upper bound: greedy variants, then a width-capped beam search
    (branch on the lowest uncovered element, keep the states with
    fewest uncovered elements, pruned to covers that would beat the
    incumbent).  Beam search finds the optimum incumbent on dense
    regular instances far more often than randomised greedy, which
    matters because proving optimality is much cheaper once the
    incumbent is optimal (the waste budget collapses).
  * Exact branch-and-bound, branching on an uncovered element
    (sampled minimum-remaining-values among the first few uncovered
    elements, using viable-candidate counts), candidates filtered by
    the waste budget: with `room-1` sets allowed to beat the
    incumbent, a set used now or later must newly cover at least
    pc - (room-2)*kmax elements, so weaker candidates are dropped
    in the parent instead of recursing into dead children.
    Branch i takes the i-th candidate and excludes earlier
    candidates (standard partition; excluded sets are masked out of
    the packed gains, so bounds stay valid and get stronger).
    Pruning bounds:
      - counting / waste budget,
      - top-gains bound: the sum of the largest `room-1` current
        gains must reach the uncovered count.  Gains of all sets
        are obtained in packed SWAR form (8 bits per set in one
        big int, summed from precomputed 8-element chunk tables),
        and the bound is evaluated as a deficit over gain
        thresholds with early exit, so it costs a few big-int ops
        per node instead of a loop over all sets,
      - packing bound on sparse components (where neighbourhoods
        are small enough for it to bite),
      - transposition table (uncovered mask -> fewest sets used).
    Elements are relabelled by increasing coverer count so the
    branch element is near the lowest set bit.
"""

import sys

sys.setrecursionlimit(10000)


# --------------------------------------------------------------------------
# Parsing: fast path for the spec format, tolerant fallback otherwise.
# --------------------------------------------------------------------------

def _parse_fast(nums):
    """Parse spec format exactly; return cases or None to fall back."""
    n = len(nums)
    if n == 0:
        return None
    t = nums[0]
    if t < 0 or t > 100000:
        return None
    pos = 1
    cases = []
    for _ in range(t):
        if pos + 1 >= n:
            return None
        u, m = nums[pos], nums[pos + 1]
        pos += 2
        if u < 0 or u > 4096 or m < 0 or m > 100000:
            return None
        masks = []
        seen_zero = False
        seen_u = False
        for _ in range(m):
            if pos >= n:
                return None
            k = nums[pos]
            pos += 1
            if k < 0 or pos + k > n:
                return None
            mask = 0
            for i in nums[pos:pos + k]:
                if i < 0 or i > u:
                    return None
                if i == 0:
                    seen_zero = True
                elif i == u:
                    seen_u = True
                mask |= 1 << i
            pos += k
            masks.append(mask)
        if seen_u:
            if not seen_zero:
                # Clearly 1-based indices.
                masks = [mask >> 1 for mask in masks]
            else:
                universe = (1 << u) - 1
                masks = [mask & universe for mask in masks]
        cases.append((u, masks))
    if pos != n:
        return None
    return cases


def _parse_cases(nums, has_t):
    """Tolerant fallback parser (old behaviour)."""
    pos = 0
    n = len(nums)
    if has_t:
        if n == 0:
            return None
        t = nums[0]
        pos = 1
        if t < 0 or t > 100000:
            return None
    else:
        t = None
    cases = []
    while True:
        if t is not None and len(cases) >= t:
            break
        if pos >= n:
            break
        if pos + 1 >= n:
            return None
        u, m = nums[pos], nums[pos + 1]
        pos += 2
        if u < 0 or u > 4096 or m < 0 or m > 100000:
            return None
        raw_sets = []
        for _ in range(m):
            if pos >= n:
                return None
            k = nums[pos]
            pos += 1
            if k < 0 or pos + k > n:
                return None
            raw_sets.append(nums[pos:pos + k])
            pos += k
        shift = 0
        if u > 0:
            seen_u = False
            seen_zero = False
            for s in raw_sets:
                for i in s:
                    if i == u:
                        seen_u = True
                    elif i == 0:
                        seen_zero = True
            if seen_u and not seen_zero:
                shift = 1
        masks = []
        for s in raw_sets:
            mask = 0
            for i in s:
                i -= shift
                if 0 <= i < u:
                    mask |= 1 << i
            masks.append(mask)
        cases.append((u, masks))
    if t is not None and len(cases) != t:
        return None
    if pos != n:
        return None
    if not cases and t != 0:
        return None
    return cases


def parse(data):
    nums = list(map(int, data.split()))
    if not nums:
        return []
    cases = _parse_fast(nums)
    if cases is not None:
        return cases
    cases = _parse_cases(nums, True)
    if cases is not None:
        return cases
    cases = _parse_cases(nums, False)
    if cases is not None:
        return cases
    return []


# --------------------------------------------------------------------------
# Reductions
# --------------------------------------------------------------------------

def reduce_instance(universe, sets):
    """Safe reductions to a fixed point.

    Returns (forced_count, universe, sets) or None if infeasible."""
    forced = 0
    sets = [s & universe for s in sets]
    while True:
        sets = list(dict.fromkeys(s for s in sets if s))
        if not universe:
            return forced, 0, []
        union = 0
        for s in sets:
            union |= s
        if union & universe != universe:
            return None

        # coverers[e] = bitmask over set indices covering e.
        coverers = {}
        rest = universe
        while rest:
            lsb = rest & -rest
            coverers[lsb.bit_length() - 1] = 0
            rest ^= lsb
        for idx, s in enumerate(sets):
            bit = 1 << idx
            rest = s
            while rest:
                lsb = rest & -rest
                coverers[lsb.bit_length() - 1] |= bit
                rest ^= lsb

        # Forced sets: an element with a single covering set.
        forced_idx = set()
        for c in coverers.values():
            if c and (c & (c - 1)) == 0:
                forced_idx.add(c.bit_length() - 1)
        if forced_idx:
            covered = 0
            for idx in forced_idx:
                covered |= sets[idx]
            forced += len(forced_idx)
            universe &= ~covered
            sets = [s & universe for i, s in enumerate(sets)
                    if i not in forced_idx]
            continue

        changed = False

        # Redundant elements: b is redundant if some a != b has
        # coverers[a] subset of coverers[b] (for equal coverer sets
        # keep the smaller index; simultaneous removal is then safe
        # by transitivity).
        elems = sorted(coverers,
                       key=lambda e: (coverers[e].bit_count(), e))
        freqs = [coverers[e].bit_count() for e in elems]
        redundant = 0
        if freqs[0] == freqs[-1]:
            # Equal frequencies: subset implies equal coverer sets.
            seen = {}
            for e in elems:
                c = coverers[e]
                if c in seen:
                    redundant |= 1 << e
                else:
                    seen[c] = e
        else:
            for bi, b in enumerate(elems):
                cb = coverers[b]
                fb = freqs[bi]
                for ai in range(bi + 1):
                    a = elems[ai]
                    if a == b:
                        continue
                    if freqs[ai] == fb and a > b:
                        continue
                    ca = coverers[a]
                    if ca | cb == cb:
                        redundant |= 1 << b
                        break
        if redundant:
            universe &= ~redundant
            sets = [s & universe for s in sets]
            changed = True

        # Dominated sets: keep only maximal sets.  Equal-size
        # distinct sets cannot dominate each other.
        sizes = [s.bit_count() for s in sets]
        if sizes and min(sizes) != max(sizes):
            order = sorted(range(len(sets)), key=lambda i: -sizes[i])
            keep = []
            for i in order:
                s = sets[i]
                dominated = False
                for t in keep:
                    if s | t == t:
                        dominated = True
                        break
                if not dominated:
                    keep.append(s)
            if len(keep) != len(sets):
                sets = keep
                changed = True

        if not changed:
            return forced, universe, sets


def components(universe, sets):
    """Connected components (elements linked by sharing a set)."""
    neighbour = {}
    rest = universe
    while rest:
        lsb = rest & -rest
        neighbour[lsb.bit_length() - 1] = 0
        rest ^= lsb
    for s in sets:
        rest = s
        while rest:
            lsb = rest & -rest
            neighbour[lsb.bit_length() - 1] |= s
            rest ^= lsb
    comps = []
    remaining = universe
    while remaining:
        lsb = remaining & -remaining
        comp = 0
        frontier = lsb
        while frontier:
            comp |= frontier
            nxt = 0
            rest = frontier
            while rest:
                b = rest & -rest
                nxt |= neighbour[b.bit_length() - 1]
                rest ^= b
            frontier = nxt & ~comp
        comp &= universe
        comps.append((comp, [s for s in sets if s & comp]))
        remaining &= ~comp
    return comps


# --------------------------------------------------------------------------
# Upper bounds
# --------------------------------------------------------------------------

def greedy_cover(universe, sets, limit=10 ** 9):
    uncovered = universe
    used = 0
    while uncovered:
        if used + 1 >= limit:
            return limit
        best_gain = 0
        choice = -1
        for i, s in enumerate(sets):
            g = (s & uncovered).bit_count()
            if g > best_gain:
                best_gain = g
                choice = i
        if best_gain == 0:
            return 10 ** 9
        uncovered &= ~sets[choice]
        used += 1
    return used


def beam_cover(universe, coverers, kmax, best, width, reverse=False):
    """Beam search for a cover with fewer than `best` sets.

    Returns the size of a cover found (< best) or `best` if none.
    States are uncovered masks; each level branches on one uncovered
    element and keeps the `width` states with fewest uncovered
    elements.  States that cannot beat `best` within the waste
    budget are pruned, so the search stops at depth best-1."""
    states = [universe]
    depth = 0
    while states and depth < best - 1:
        rem = best - 1 - depth - 1  # sets left after this level
        cap = rem * kmax
        children = {}
        for unc in states:
            if reverse:
                e = unc.bit_length() - 1
            else:
                e = (unc & -unc).bit_length() - 1
            for s in coverers[e]:
                child = unc & ~s
                if child not in children:
                    pc = child.bit_count()
                    if pc <= cap:
                        children[child] = pc
        depth += 1
        if 0 in children:
            return depth
        if not children:
            return best
        if len(children) > width:
            states = sorted(children, key=children.get)[:width]
        else:
            states = list(children)
    return best


# --------------------------------------------------------------------------
# Component solver
# --------------------------------------------------------------------------

def solve_component(comp_universe, comp_sets):
    # --- relabel elements: fewest coverers first -------------------
    elems = []
    rest = comp_universe
    while rest:
        lsb = rest & -rest
        elems.append(lsb.bit_length() - 1)
        rest ^= lsb
    freq = {e: 0 for e in elems}
    neighbour0 = {e: 0 for e in elems}
    for s in comp_sets:
        rest = s & comp_universe
        while rest:
            lsb = rest & -rest
            e = lsb.bit_length() - 1
            freq[e] += 1
            neighbour0[e] |= s
            rest ^= lsb
    order = sorted(elems,
                   key=lambda e: (freq[e], -neighbour0[e].bit_count()))
    remap = {old: new for new, old in enumerate(order)}
    n = len(order)
    universe = (1 << n) - 1
    sets = []
    for s in comp_sets:
        out = 0
        rest = s & comp_universe
        while rest:
            lsb = rest & -rest
            out |= 1 << remap[lsb.bit_length() - 1]
            rest ^= lsb
        if out:
            sets.append(out)
    sets = list(dict.fromkeys(sets))
    # Larger sets first: better greedy / candidate tie-breaking.
    sets.sort(key=lambda s: -s.bit_count())
    m = len(sets)
    coverer_lists = [[] for _ in range(n)]
    for s in sets:
        rest = s
        while rest:
            lsb = rest & -rest
            coverer_lists[lsb.bit_length() - 1].append(s)
            rest ^= lsb
    coverers = [tuple(c) for c in coverer_lists]
    coverer_idx_lists = [[] for _ in range(n)]
    for i, s_ in enumerate(sets):
        rest = s_
        while rest:
            lsb = rest & -rest
            coverer_idx_lists[lsb.bit_length() - 1].append((1 << i, s_))
            rest ^= lsb
    coverers_idx = [tuple(c) for c in coverer_idx_lists]
    field_mask = ([0xFF << (8 * i) for i in range(m)]
                  if m <= 256 else [0] * m)
    neighbour = []
    for e in range(n):
        nb = 0
        for s in coverers[e]:
            nb |= s
        neighbour.append(nb)
    sizes = [s.bit_count() for s in sets]
    kmax = sizes[0] if sizes else 0
    avg_freq = sum(sizes) / n if n else 0.0
    avg_neigh = (sum(nb.bit_count() for nb in neighbour) / n
                 if n else 0.0)

    # --- root lower bounds ------------------------------------------
    lower = -(-n // kmax) if kmax else n
    acc = 0
    for i, g in enumerate(sizes):  # sizes already descending
        acc += g
        if acc >= n:
            if i + 1 > lower:
                lower = i + 1
            break
    # Packing bounds (two orders).
    for pack_order in (range(n),
                       sorted(range(n),
                              key=lambda e: neighbour[e].bit_count())):
        avail = universe
        count = 0
        for e in pack_order:
            if avail >> e & 1:
                count += 1
                avail &= ~neighbour[e]
                if not avail:
                    break
        if count > lower:
            lower = count
    pack_order_extra = tuple(
        (1 << e, neighbour[e]) for e in
        sorted(range(n), key=lambda e: neighbour[e].bit_count()))

    # --- upper bound: greedy variants -------------------------------
    best = greedy_cover(universe, sets)
    if best > lower:
        rev = sets[::-1]
        cand = greedy_cover(universe, rev, limit=best)
        if cand < best:
            best = cand
    if best <= lower:
        return best

    # Cheap dual-ascent fractional packing bound, only when the
    # instance is heterogeneous enough for it to possibly beat the
    # counting bound (on regular instances it provably cannot).
    if best - lower >= 2 and n >= 16 and sizes[-1] < kmax:
        coverer_idx = [[] for _ in range(n)]
        for i, s in enumerate(sets):
            rest = s
            while rest:
                lsb = rest & -rest
                coverer_idx[lsb.bit_length() - 1].append(i)
                rest ^= lsb
        freqs = [len(c) for c in coverer_idx]
        orders = (sorted(range(n), key=lambda e: freqs[e]),
                  sorted(range(n), key=lambda e: -freqs[e]),
                  list(range(n)),
                  list(range(n - 1, -1, -1)))
        dual_best = 0.0
        for ord_e in orders:
            resid = [1.0] * m
            total = 0.0
            for e in ord_e:
                cov = coverer_idx[e]
                delta = min(resid[i] for i in cov)
                if delta > 0.0:
                    total += delta
                    for i in cov:
                        resid[i] -= delta
            if total > dual_best:
                dual_best = total
        x = dual_best - 1e-9
        dual_lb = int(x) + (1 if x > int(x) else 0)
        if dual_lb > lower:
            lower = dual_lb
            if best <= lower:
                return best

    # --- upper bound: beam search -----------------------------------
    if n >= 12 and (kmax >= 4 or avg_freq >= 7):
        regularish = sizes[0] - sizes[-1] <= 2 or avg_freq >= 8
        if n < 24:
            width = 48
        elif regularish and (best - lower >= 2 or avg_freq >= 10):
            width = 160
        elif regularish:
            width = 96
        else:
            width = 64
        for reverse in (False, True):
            cand = beam_cover(universe, coverers, kmax, best, width,
                              reverse=reverse)
            if cand < best:
                best = cand
                if best <= lower:
                    return best
            if best - lower < 2 or not regularish:
                # Gap is 1: searching for a lower-bound cover with
                # a second beam pass rarely pays for itself; the
                # exact search handles it.
                break

    # --- SWAR packed gains for the top-gains bound ------------------
    # Field i (8 bits) of the packed int holds gain of set i.
    # Valid while gains <= n <= 100 (no inter-field carry when the
    # threshold bias 128-T is added) and m is not huge.
    use_swar = 16 <= n <= 100 and m <= 128 and avg_freq >= 3.0 and kmax >= 4
    if use_swar:
        a_elem = [0] * n          # packed unit vectors per element
        e_flags = [0] * n         # high-bit flags of coverers
        for i, s in enumerate(sets):
            bit = 1 << (8 * i)
            flag = bit << 7
            rest = s
            while rest:
                lsb = rest & -rest
                e = lsb.bit_length() - 1
                a_elem[e] |= bit
                e_flags[e] |= flag
                rest ^= lsb
        # Chunk tables: tables[c][mask] = packed gains contributed
        # by the elements of chunk c selected by mask.
        tables = []
        for start in range(0, n, 8):
            width_bits = min(8, n - start)
            tab = [0] * (1 << width_bits)
            for mask in range(1, 1 << width_bits):
                lsb = mask & -mask
                tab[mask] = tab[mask ^ lsb] + a_elem[start
                                                     + lsb.bit_length()
                                                     - 1]
            tables.append(tab)
        while len(tables) < 5:
            tables.append([0] * 256)
        t0, t1, t2, t3, t4 = tables[:5]
        extra_tables = tables[5:]
        # Repeated-field constants: R has 1 in every field.
        rep = ((1 << (8 * m)) - 1) // 255 if m else 0
        high = rep << 7
        bias = [0] * (kmax + 2)
        for t in range(1, kmax + 2):
            bias[t] = (128 - t) * rep
    else:
        t0 = t1 = t2 = t3 = t4 = None
        extra_tables = []
        e_flags = None
        high = 0
        bias = None

    use_packing = avg_neigh <= 0.55 * n
    memo = {}
    memo_get = memo.get

    # --- exact branch-and-bound --------------------------------------
    def dfs(uncovered, depth, pc, excluded, excl_fields):
        nonlocal best
        if not uncovered:
            if depth < best:
                best = depth
            return
        key = uncovered | (excluded << n)
        seen = memo_get(key)
        if seen is not None and seen <= depth:
            return
        memo[key] = depth
        room = best - depth
        if room <= 1:
            return
        t = room - 1               # sets allowed to beat incumbent
        waste = t * kmax - pc
        if waste < 0:
            return
        min_gain = pc - (t - 1) * kmax
        if min_gain < 1:
            min_gain = 1

        branch_e = -1
        if use_swar:
            packed = (t0[uncovered & 255]
                      + t1[(uncovered >> 8) & 255]
                      + t2[(uncovered >> 16) & 255]
                      + t3[(uncovered >> 24) & 255]
                      + t4[(uncovered >> 32) & 255])
            for j, tab in enumerate(extra_tables):
                packed += tab[(uncovered >> (40 + 8 * j)) & 255]
            if excl_fields:
                packed &= ~excl_fields
            # Top-gains bound as a deficit over thresholds:
            # sum of largest t gains = t*kmax - deficit, where
            # deficit = sum_T max(0, t - #{sets with gain >= T}).
            # Prune if deficit > waste.  Counts are monotone in T,
            # so stop at the first threshold with count >= t.
            deficit = 0
            for thr in range(kmax, 0, -1):
                cnt = ((packed + bias[thr]) & high).bit_count()
                if cnt >= t:
                    break
                deficit += t - cnt
                if deficit > waste:
                    return
            # Sampled MRV: among the first few uncovered elements,
            # branch on the one with fewest viable coverers
            # (gain >= min_gain).  Zero viable coverers prunes.
            viable = (packed + bias[min_gain]) & high
            rest = uncovered
            scanned = 0
            best_cnt = 10 ** 9
            while rest and scanned < 4:
                lsb = rest & -rest
                e = lsb.bit_length() - 1
                rest ^= lsb
                scanned += 1
                cnt = (viable & e_flags[e]).bit_count()
                if cnt == 0:
                    return
                if cnt < best_cnt:
                    best_cnt = cnt
                    branch_e = e
                    if cnt == 1:
                        break
        if use_packing:
            avail = uncovered
            count = 0
            while avail:
                lsb = avail & -avail
                count += 1
                if count >= room:
                    return
                avail &= ~neighbour[lsb.bit_length() - 1]
                if avail and count + -(-avail.bit_count()
                                        // kmax) >= room:
                    return
            if depth <= 2:
                avail = uncovered
                count = 0
                for bit, nb in pack_order_extra:
                    if avail & bit:
                        count += 1
                        if count >= room:
                            return
                        avail &= ~nb
                        if not avail:
                            break
        if branch_e < 0:
            branch_e = (uncovered & -uncovered).bit_length() - 1

        cands = []
        for bit, s in coverers_idx[branch_e]:
            if excluded & bit:
                continue
            cov = s & uncovered
            g = cov.bit_count()
            if g >= min_gain:
                cands.append((g, cov, bit))
        if not cands:
            return
        if len(cands) > 1:
            cands.sort(reverse=True)
            kept = []
            kept_covs = []
            for g, cov, bit in cands:
                dominated = False
                for og, other in kept_covs:
                    if og > g:
                        if cov | other == other:
                            dominated = True
                            break
                    elif cov == other:
                        dominated = True
                        break
                if not dominated:
                    kept.append((g, cov, bit))
                    kept_covs.append((g, cov))
            cands = kept
        nd = depth + 1
        excl = excluded
        excl_f = excl_fields
        for g, cov, bit in cands:
            if best <= nd:
                break
            dfs(uncovered & ~cov, nd, pc - g, excl | bit,
                excl_f | field_mask[bit.bit_length() - 1])
            excl |= bit
            excl_f |= field_mask[bit.bit_length() - 1]

    dfs(universe, 0, n, 0, 0)
    return best


def solve_case(u, masks):
    if u == 0:
        return 0
    universe = (1 << u) - 1
    union = 0
    for s in masks:
        union |= s
    if union & universe != universe:
        return -1
    reduced = reduce_instance(universe, masks)
    if reduced is None:
        return -1
    forced, universe, sets = reduced
    if not universe:
        return forced
    total = forced
    for comp_universe, comp_sets in components(universe, sets):
        total += solve_component(comp_universe, comp_sets)
    return total


def main():
    data = sys.stdin.buffer.read()
    if not data.split():
        return
    cases = parse(data)
    out = [str(solve_case(u, masks)) for u, masks in cases]
    sys.stdout.write("\n".join(out))
    if out:
        sys.stdout.write("\n")


if __name__ == "__main__":
    main()
