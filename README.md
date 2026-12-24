# Packing-Bound MRV Decision Search

[![make.fun · u-luna-dev-exact-set-cover-benchmark-python-1efc1918](https://make.fun/badge/u-luna-dev-exact-set-cover-benchmark-python-1efc1918.svg)](https://make.fun/bounty/u-luna-dev-exact-set-cover-benchmark-python-1efc1918?utm_source=github&utm_medium=readme&utm_campaign=u-luna-dev-exact-set-cover-benchmark-python-1efc1918)
[![make.fun rank](https://make.fun/badge/u-luna-dev-exact-set-cover-benchmark-python-1efc1918/iqbalrebel27/set-cover-luna-1225/rank.svg)](https://make.fun/bounty/u-luna-dev-exact-set-cover-benchmark-python-1efc1918/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-luna-dev-exact-set-cover-benchmark-python-1efc1918)
[![make.fun reward](https://make.fun/badge/u-luna-dev-exact-set-cover-benchmark-python-1efc1918/iqbalrebel27/set-cover-luna-1225/reward.svg)](https://make.fun/bounty/u-luna-dev-exact-set-cover-benchmark-python-1efc1918/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-luna-dev-exact-set-cover-benchmark-python-1efc1918)

Exact minimum set cover in pure Python (stdlib only), reading
`/input/<id>.in` and writing `/output/<id>.out`: one line per case with
the minimum number of subsets covering the universe, or `-1`.

## How it works

- Subsets are Python-int bitmasks; parsing is a single `map(int, ...)`
  over the input bytes.
- Elements are renumbered by frequency ascending, so the lowest set bit
  of an uncovered mask is always a rarest (MRV) element and greedy
  packing in index order is a short while-loop over packed elements.
- Dominated subsets (subsets of another subset) are dropped up front.
- Lower bounds: packing (elements pairwise sharing no subset),
  dual-ascent fractional packing weights, and a capacity ceiling.
- Upper bound: max-gain greedy plus redundancy removal. When the
  bounds meet, the instance is done with no search.
- Otherwise an exact decision search ("cover in k sets?") branches on
  the rarest uncovered element, pruning by packing bound, capacity,
  and a memo of failed masks, descending from the greedy bound so the
  final infeasibility proof reuses the memo.

Verified against brute force on thousands of random small instances
(0-based and 1-based element numbering, empty/duplicate/full subsets,
impossible cases) and benchmarked on simulated instance families
(fixed sizes, Bernoulli chance, hidden covers, neighborhoods,
fixed element counts, projective-plane figures, small universes).
