#!/usr/bin/env python3
"""Exact minimum set cover solver.

Input (whitespace-separated integers on stdin):
    T
    For each of the T cases:
        U M
        M lines, each: k i1 i2 ... ik     (0-based element indices)

Output: one line per case, the minimum number of sets whose union is
{0, ..., U-1}, or -1 if the sets cannot cover the universe.

Constraints targeted: T <= 64, U <= 40, M <= 64.  Standard library only.

Method (exact; no approximation in the final answer):
  * Bitmask representation (Python ints, U <= 40 bits).
  * Safe reductions, iterated to a fixed point:
      - duplicate / empty set removal,
      - dominated sets (a set contained in another is never needed),
      - redundant elements (if every set covering a also covers b,
        covering a automatically covers b, so b can be dropped),
      - forced sets (an element covered by exactly one set forces it).
  * Split the remaining instance into connected components and solve
    each independently (answers add up).
  * Per component: greedy / randomised-greedy upper bound, then
    branch-and-bound branching on the uncovered element with the
    fewest covering sets.  Candidate sets that are dominated with
    respect to the still-uncovered elements are pruned.  Lower bounds
    used for pruning:
      - packing bound: a set of uncovered elements no two of which lie
        in a common set needs one distinct set per element (plus a
        prefix-residual term for elements outside the packing
        prefix's neighbourhoods),
      - counting bound: ceil(uncovered / largest set size).
    A transposition table (uncovered mask -> fewest sets used to reach
    it) prunes revisited states.  Elements are relabelled in branch
    order per component so the branch element and each packing step
    are the lowest set bit of a mask.
"""

import random
import sys

sys.setrecursionlimit(10000)


# --------------------------------------------------------------------------
# Parsing
# --------------------------------------------------------------------------

def _parse_cases(nums, has_t):
    """Try to parse `nums` as cases; return list of (U, [mask, ...]) or None
    if the tokens do not fit exactly."""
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
        # Tolerate 1-based indices: if some index equals U and none is 0,
        # the case must be 1-based.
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
    # Spec format has a leading T; if the tokens do not fit that exactly,
    # fall back to cases-until-EOF without a leading T.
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

def _coverers(universe, sets):
    """coverers[e] = bitmask over set indices covering element e."""
    cov = {}
    rest = universe
    while rest:
        lsb = rest & -rest
        cov[lsb.bit_length() - 1] = 0
        rest ^= lsb
    for idx, s in enumerate(sets):
        rest = s & universe
        bit = 1 << idx
        while rest:
            lsb = rest & -rest
            cov[lsb.bit_length() - 1] |= bit
            rest ^= lsb
    return cov


def reduce_instance(universe, sets):
    """Apply safe reductions to a fixed point.

    Returns (forced_count, universe, sets) or None if infeasible.
    """
    forced = 0
    sets = [s & universe for s in sets]
    while True:
        # Drop empty and duplicate sets.
        sets = list(dict.fromkeys(s for s in sets if s))
        if not universe:
            return forced, 0, []
        union = 0
        for s in sets:
            union |= s
        if union & universe != universe:
            return None

        changed = False
        cov = _coverers(universe, sets)

        # Forced sets: an element with a single covering set.
        forced_idx = set()
        for e, c in cov.items():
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

        # Redundant elements: b is redundant if some other element a is
        # covered only by sets that also cover b (coverers[a] subset of
        # coverers[b]).  For equal coverer sets keep the smaller index,
        # which also makes simultaneous removal safe by transitivity.
        elems = sorted(cov)
        redundant = 0
        for b in elems:
            cb = cov[b]
            for a in elems:
                if a == b:
                    continue
                ca = cov[a]
                if ca | cb == cb and (ca != cb or a < b):
                    redundant |= 1 << b
                    break
        if redundant:
            universe &= ~redundant
            sets = [s & universe for s in sets]
            changed = True

        # Dominated sets: s strictly contained in another set t.
        if sets:
            keep = []
            for i, s in enumerate(sets):
                dominated = False
                for j, t in enumerate(sets):
                    if i != j and s != t and s | t == t:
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
    """Split into connected components (elements linked by sharing a set).
    Returns list of (component_universe, [sets inside it])."""
    # neighbour[e] = union of sets containing e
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
# Upper bounds (heuristics; exactness comes from branch-and-bound)
# --------------------------------------------------------------------------

def greedy_cover(universe, sets, rng=None, slack=0.0, limit=10 ** 9):
    """Greedy cover; optionally randomised (GRASP-style) using `rng`.

    Returns the number of sets used, or a value >= limit as soon as it is
    clear this run cannot beat `limit`."""
    uncovered = universe
    used = 0
    if rng is None:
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
    while uncovered:
        if used + 1 >= limit:
            return limit
        gains = [(s & uncovered).bit_count() for s in sets]
        best_gain = max(gains)
        if best_gain == 0:
            return 10 ** 9
        threshold = best_gain * (1.0 - slack)
        cand = [i for i, g in enumerate(gains) if g >= threshold and g]
        # Weight by gain^2 so near-best sets are favoured.
        total = 0
        for i in cand:
            total += gains[i] * gains[i]
        r = rng.random() * total
        choice = cand[-1]
        acc = 0
        for i in cand:
            acc += gains[i] * gains[i]
            if r <= acc:
                choice = i
                break
        uncovered &= ~sets[choice]
        used += 1
    return used


# Randomised-greedy effort, by incumbent/lower-bound gap.  Tuned by
# ablation on random U=40, M=64 instances: restarts almost never pay
# for themselves there (branch-and-bound's first dive finds a good
# incumbent anyway), so they are kept only as insurance for greedy
# traps, where a large gap signals that a better incumbent would
# prune the search substantially.
GRASP_BUDGETS = {3: (20, 10), 4: (60, 20)}  # gap -> (budget, stale)
GRASP_BIG = (300, 80)                        # gap >= 5


def upper_bound(universe, sets, lower):
    best = greedy_cover(universe, sets)
    if best <= lower:
        return best
    # Deterministic tie-breaking variants: ordering sets by size changes
    # which max-gain set greedy picks first.
    by_size = sorted(sets, key=lambda s: -s.bit_count())
    best = min(best, greedy_cover(universe, by_size, limit=best))
    if best <= lower:
        return best
    by_size.reverse()
    best = min(best, greedy_cover(universe, by_size, limit=best))
    if best <= lower:
        return best
    # Randomised restarts, with an early stop when they stop helping.
    gap = best - lower
    if gap >= 5:
        budget, stale_limit = GRASP_BIG
    elif gap in GRASP_BUDGETS:
        budget, stale_limit = GRASP_BUDGETS[gap]
    else:
        return best
    rng = random.Random(0x5EED + universe + len(sets) * 131)
    stale = 0
    for _ in range(budget):
        roll = rng.random()
        slack = 0.15 if roll < 0.4 else (0.3 if roll < 0.8 else 0.45)
        cand = greedy_cover(universe, sets, rng=rng, slack=slack,
                            limit=best)
        if cand < best:
            best = cand
            stale = 0
            if best <= lower:
                break
        else:
            stale += 1
            if stale >= stale_limit:
                break
    return best


# --------------------------------------------------------------------------
# Lower bounds
# --------------------------------------------------------------------------

class Component:
    """Precomputed data for one connected component.

    Elements are relabelled in branch order (fewest covering sets
    first, ties towards larger neighbourhoods), so in the hot search
    loop the branch element is the lowest set bit of the uncovered
    mask, and a greedy packing in the same order is just repeatedly
    taking the lowest set bit of the available mask and deleting its
    neighbourhood -- no scanning over absent elements."""

    __slots__ = ("universe", "sets", "coverer_masks",
                 "pack_order_extra", "neighbour", "max_set_size")

    def __init__(self, universe, sets):
        self.universe = universe
        self.sets = sets
        elems = []
        rest = universe
        while rest:
            lsb = rest & -rest
            elems.append(lsb.bit_length() - 1)
            rest ^= lsb
        size = (max(elems) + 1) if elems else 0
        self.coverer_masks = [()] * size
        neighbour = [0] * size
        for e in elems:
            bit = 1 << e
            cov = tuple(s for s in sets if s & bit)
            self.coverer_masks[e] = cov
            nb = 0
            for s in cov:
                nb |= s
            neighbour[e] = nb & universe
        # Relabel elements in branch order: fewest covering sets first,
        # ties towards larger neighbourhoods (covering such an element
        # constrains more).
        order = sorted(elems,
                       key=lambda e: (len(self.coverer_masks[e]),
                                      -neighbour[e].bit_count()))
        remap = {old: new for new, old in enumerate(order)}
        def remap_mask(mask):
            out = 0
            rest = mask
            while rest:
                lsb = rest & -rest
                out |= 1 << remap[lsb.bit_length() - 1]
                rest ^= lsb
            return out
        self.universe = remap_mask(universe)
        self.sets = [remap_mask(s) for s in sets]
        elems = list(range(len(order)))
        self.coverer_masks = [()] * len(order)
        neighbour = [0] * len(order)
        for e in elems:
            bit = 1 << e
            cov = tuple(s for s in self.sets if s & bit)
            self.coverer_masks[e] = cov
            nb = 0
            for s in cov:
                nb |= s
            neighbour[e] = nb & self.universe
        self.neighbour = neighbour
        # Second packing order (smallest neighbourhood first), used at
        # the root and near it, where nodes are few and a stronger
        # bound pays off.
        self.pack_order_extra = tuple(
            (1 << e, neighbour[e]) for e in
            sorted(elems, key=lambda e: neighbour[e].bit_count()))
        self.max_set_size = max((s.bit_count() for s in self.sets),
                                default=0)

    def lower_bound(self, uncovered, cap):
        """Lower bound on sets still needed; may return any value >= cap
        once pruning is already justified."""
        if not uncovered:
            return 0
        pc = uncovered.bit_count()
        # Counting bound.
        bound = -(-pc // self.max_set_size) if self.max_set_size else pc
        if bound >= cap:
            return bound
        neighbour = self.neighbour
        avail = uncovered
        count = 0
        while avail:
            lsb = avail & -avail
            count += 1
            if count >= cap:
                return count
            avail &= ~neighbour[lsb.bit_length() - 1]
        if count > bound:
            bound = count
        avail = uncovered
        count = 0
        for bit, nb in self.pack_order_extra:
            if avail & bit:
                count += 1
                if count >= cap:
                    return count
                avail &= ~nb
                if not avail:
                    break
        if count > bound:
            bound = count
        return bound


# --------------------------------------------------------------------------
# Exact branch-and-bound
# --------------------------------------------------------------------------

def solve_component(universe, sets):
    comp = Component(universe, sets)
    universe, sets = comp.universe, comp.sets
    root_lb = comp.lower_bound(universe, 10 ** 9)
    best = upper_bound(universe, sets, root_lb)
    if best <= root_lb:
        return best

    coverer_masks = comp.coverer_masks
    pack_order_extra = comp.pack_order_extra
    neighbour = comp.neighbour
    max_set_size = comp.max_set_size
    memo = {}
    memo_get = memo.get

    # DFS branch-and-bound.  Recursion depth is at most the answer
    # (<= U <= 40).  The lower-bound test is inlined: it only has to
    # decide whether the bound reaches `room` (then this node cannot
    # beat the incumbent), so both bounds early-exit at that point.
    def dfs(uncovered, depth, pc):
        nonlocal best
        if not uncovered:
            if depth < best:
                best = depth
            return
        # Transposition table: reached this state with no more sets before.
        seen = memo_get(uncovered)
        if seen is not None and seen <= depth:
            return
        memo[uncovered] = depth

        # Prune if even the lower bound cannot beat the incumbent:
        # need depth + lb < best, i.e. lb < best - depth = room.
        room = best - depth
        if room <= 1:
            # Any cover from here needs >= 1 more set, totalling at
            # least depth + 1 >= best.
            return
        if room <= pc:
            # Counting bound: ceil(pc / largest set size) >= room?
            if pc > (room - 1) * max_set_size:
                return
            # Packing bound: greedily build a set of uncovered elements
            # no two in a common set; reaching `room` of them prunes.
            # Elements are labelled in branch order, so the next
            # packing element is the lowest set bit of `avail`.
            avail = uncovered
            count = 0
            while avail:
                lsb = avail & -avail
                count += 1
                if count >= room:
                    return
                avail &= ~neighbour[lsb.bit_length() - 1]
                if avail and count + -(-avail.bit_count()
                                        // max_set_size) >= room:
                    # Prefix-residual bound: the `count` distinct sets
                    # covering the packing elements so far lie inside
                    # their neighbourhoods, so elements still in
                    # `avail` need further sets.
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

        # Branch on the uncovered element with fewest covering sets:
        # the lowest set bit, by the relabelling in Component.
        branch_elem = (uncovered & -uncovered).bit_length() - 1

        # Candidate sets covering that element, largest new coverage
        # first, dropping any dominated w.r.t. the uncovered elements.
        cands = [(-(cov := s & uncovered).bit_count(), cov)
                 for s in coverer_masks[branch_elem]]
        cands.sort()
        kept = []
        kept_covs = []
        for neg_gain, cov in cands:
            dominated = False
            for other in kept_covs:
                if cov | other == other:
                    dominated = True
                    break
            if not dominated:
                kept.append((-neg_gain, cov))
                kept_covs.append(cov)

        nd = depth + 1
        for gain, cov in kept:
            # A sibling totals at least nd, so it cannot beat an
            # incumbent of nd or less.
            if best <= nd:
                break
            dfs(uncovered & ~cov, nd, pc - gain)

    dfs(universe, 0, universe.bit_count())
    return best


def solve_case(u, masks):
    if u == 0:
        return 0
    universe = (1 << u) - 1
    union = 0
    for s in masks:
        union |= s
    if union != universe:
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
    cases = parse(data)
    out = [str(solve_case(u, masks)) for u, masks in cases]
    sys.stdout.write("\n".join(out))
    if out:
        sys.stdout.write("\n")


if __name__ == "__main__":
    main()
