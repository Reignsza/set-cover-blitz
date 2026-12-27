# Set Cover Blitz — exact minimum set cover (v2)

Exact solver for the Make.fun free bounty
`u-bryanphan-set-cover-blitz-minimum-subsets-in-least-bce0e499`.
Pure Python 3 standard library.

Input: `T`, then per case `U M` and M lines `k i1 ... ik` (0-based).
Output per case: minimum number of sets covering `0..U-1`, or `-1`.

v2 improvements over v1 (all exactness-preserving): waste-budget
candidate filtering, beam-search upper bound, SWAR packed top-gains
lower bound, sibling-exclusion branching, sampled MRV, leaner
reductions/parse. Measured 5.5x faster overall on a 12-suite hard
benchmark (regular incidence up to 14x); T=64 regular k5 file
6.22s -> 0.58s. Verified vs brute force on 6,307 cases, 0 mismatches;
sample outputs 2 / -1.

MIT — see LICENSE.

[![make.fun · u-bryanphan-set-cover-blitz-minimum-subsets-in-least-bce0e499](https://make.fun/badge/u-bryanphan-set-cover-blitz-minimum-subsets-in-least-bce0e499.svg)](https://make.fun/bounty/u-bryanphan-set-cover-blitz-minimum-subsets-in-least-bce0e499?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-set-cover-blitz-minimum-subsets-in-least-bce0e499)
[![rank](https://make.fun/badge/u-bryanphan-set-cover-blitz-minimum-subsets-in-least-bce0e499/Reignsza/set-cover-blitz/rank.svg)](https://make.fun/bounty/u-bryanphan-set-cover-blitz-minimum-subsets-in-least-bce0e499/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-set-cover-blitz-minimum-subsets-in-least-bce0e499)
[![reward](https://make.fun/badge/u-bryanphan-set-cover-blitz-minimum-subsets-in-least-bce0e499/Reignsza/set-cover-blitz/reward.svg)](https://make.fun/bounty/u-bryanphan-set-cover-blitz-minimum-subsets-in-least-bce0e499?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-set-cover-blitz-minimum-subsets-in-least-bce0e499)
