# Sliding 15-Puzzle Blitz: Fastest Solver

![make.fun](https://make.fun/badge/u-bryanphan-sliding-15-puzzle-blitz-fastest-solver-15911012.svg)
![rank](https://make.fun/badge/u-bryanphan-sliding-15-puzzle-blitz-fastest-solver-15911012/sanzuyy/sliding-15-puzzle-blitz/rank.svg)
![reward](https://make.fun/badge/u-bryanphan-sliding-15-puzzle-blitz-fastest-solver-15911012/sanzuyy/sliding-15-puzzle-blitz/reward.svg)

Entry for the [Sliding 15-Puzzle Blitz bounty on make.fun](https://make.fun/bounty/u-bryanphan-sliding-15-puzzle-blitz-fastest-solver-15911012).

`main.py` reads a file of 4x4 sliding-puzzle boards (four lines each,
0 = blank) and writes, one per line, the fewest single-tile slides that
solve each board.

## Method

Disjoint additive pattern databases: two partitions of the tiles
(5+5+5 and 4+4+4+3) each give an admissible heuristic. For every group,
a precomputed table holds the fewest moves of that group's tiles needed
to bring them home, with the blank tracked and moves of other tiles
free; the heuristic is the max of the two partition sums. The seven
tables ship in `tables.txt` (concatenated, lzma-compressed,
base85-encoded text) and are unpacked once per run.

Search: weighted A* (weight 1.15) finds a solution, giving an upper
bound; a depth-first branch-and-bound with a transposition table then
proves no shorter solution exists (checking bound-2, since solution
length parity is fixed by the blank's colour), repeating if it finds a
shorter one. The reported number is the proven optimum.
