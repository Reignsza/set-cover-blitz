# Set Cover Blitz — exact minimum set cover

Exact solver for the minimum set cover problem, written for the Make.fun
free bounty `u-bryanphan-set-cover-blitz-minimum-subsets-in-least-bce0e499`.
Pure Python 3 standard library, no dependencies.

## Usage

```sh
python3 main.py < input.txt
```

## Input format

Whitespace-separated integers on stdin:

```
T
U M
k i1 i2 ... ik
...            (M set lines per case)
```

- `T` — number of test cases (`T <= 64`)
- `U` — universe size, elements are `0 .. U-1` (`U <= 40`)
- `M` — number of sets (`M <= 64`)
- Each set line starts with its size `k`, followed by `k` element indices.

## Output format

One line per case: the minimum number of sets whose union is the whole
universe, or `-1` if the sets cannot cover it.

### Example

Input:

```
2
5 3
3 0 1 2
2 3 4
2 0 4
3 2
2 0 1
1 1
```

Output:

```
2
-1
```

(The first case is covered by `{0,1,2}` and `{3,4}`; in the second case
element `2` is in no set.)

## Algorithm

The answer is always exact — heuristics are used only for the initial
upper bound, never for the reported result.

1. **Bitmask representation.** Sets and the uncovered-element set are
   Python integers (up to 40 bits), so coverage operations are single
   machine-word-style bigint ops.
2. **Safe reductions**, iterated to a fixed point:
   - duplicate and empty set removal,
   - dominated sets (a set contained in another is never needed),
   - redundant elements (if every set covering `a` also covers `b`,
     covering `a` automatically covers `b`, so `b` can be dropped),
   - forced sets (an element covered by exactly one set forces it).
3. **Connected components.** The remaining instance is split into
   components (elements linked by sharing a set) and each is solved
   independently; the answers add up.
4. **Upper bound.** Deterministic greedy variants, plus randomised
   greedy (GRASP) restarts when the incumbent is far from the lower
   bound — the greedy-trap case where a better incumbent prunes a lot.
5. **Branch-and-bound.** Branch on the uncovered element with the
   fewest covering sets, trying its covering sets largest-coverage
   first and dropping candidates dominated with respect to the
   still-uncovered elements. Pruning:
   - *packing bound* — uncovered elements no two of which lie in a
     common set each need a distinct set; strengthened by a
     prefix-residual term (elements outside the neighbourhoods of a
     packing prefix need further sets beyond the prefix),
   - *counting bound* — `ceil(uncovered / largest set size)`,
   - *transposition table* — an uncovered-set state already reached
     with no more sets is never re-explored.

   Both bounds early-exit as soon as they are large enough to prune,
   and the bound test is inlined in the search loop. Elements are
   relabelled in branch order inside each component, so the branch
   element and each greedy packing step are just the lowest set bit
   of a mask — no scanning over absent elements in the hot loop.

## Performance

Measured on this machine (Python 3.12) at the maximum size
`U = 40, M = 64`:

- 200 random instances (set sizes 4–10): **~17 ms average** per case;
  a full `T = 64` file of such max-size cases runs in **~0.9 s**
  end to end.
- Structured instances (dominating set on random/cubic/grid graphs,
  vertex cover on cubic graphs, planted covers with decoys, random
  triples, arcs, skewed frequencies): **≤ ~20 ms** per case.
- Hardest distribution found: regular incidence (every element in
  exactly 8 sets of size ~5), where reductions and bounds are weakest:
  **~0.1–0.15 s average**, max observed **~0.25 s** per case. A
  hill-climbing search that mutates instances to maximise solve time
  also reached the ~1 s range on an earlier version of the solver, so
  adversarially crafted cases can be slower than random ones — the
  answer stays exact regardless.

## Correctness testing

- Sample above: output `2`, `-1`.
- 9,000 random small instances (`U <= 13, M <= 17`, plus planted /
  duplicate / dominated-set structured cases, two seeds) and 120
  medium instances (`U <= 20, M <= 26`) checked against brute force
  enumeration of all set subsets: all match.

## Edge cases

- `U = 0` → `0` (empty universe needs no sets).
- Some element in no set → `-1`.
- Empty sets, duplicate sets, and repeated indices inside a set are
  handled. Input is parsed as a token stream, so line breaks do not
  matter. As a safety net, a case whose indices are clearly 1-based
  (contains `U`, never contains `0`) is shifted to 0-based.

## License

MIT — see [LICENSE](LICENSE).


[![make.fun · u-bryanphan-set-cover-blitz-minimum-subsets-in-least-bce0e499](https://make.fun/badge/u-bryanphan-set-cover-blitz-minimum-subsets-in-least-bce0e499.svg)](https://make.fun/bounty/u-bryanphan-set-cover-blitz-minimum-subsets-in-least-bce0e499?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-set-cover-blitz-minimum-subsets-in-least-bce0e499)
[![rank](https://make.fun/badge/u-bryanphan-set-cover-blitz-minimum-subsets-in-least-bce0e499/Reignsza/set-cover-blitz/rank.svg)](https://make.fun/bounty/u-bryanphan-set-cover-blitz-minimum-subsets-in-least-bce0e499/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-set-cover-blitz-minimum-subsets-in-least-bce0e499)
[![reward](https://make.fun/badge/u-bryanphan-set-cover-blitz-minimum-subsets-in-least-bce0e499/Reignsza/set-cover-blitz/reward.svg)](https://make.fun/bounty/u-bryanphan-set-cover-blitz-minimum-subsets-in-least-bce0e499?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-set-cover-blitz-minimum-subsets-in-least-bce0e499)
