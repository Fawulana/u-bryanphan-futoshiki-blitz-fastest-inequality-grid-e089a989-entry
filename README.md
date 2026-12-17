[![make.fun bounty](https://make.fun/badge/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989.svg)](https://make.fun/c/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989)
[![make.fun rank](https://make.fun/badge/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989/Fawulana/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989-entry/rank.svg)](https://make.fun/c/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989/leaderboard)
[![make.fun reward](https://make.fun/badge/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989/Fawulana/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989-entry/reward.svg)](https://make.fun/c/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989/leaderboard)

# Futoshiki Blitz — fastest inequality grid solver

`main.py` (Python 3.13, standard library only) reads the batch in
`/input/<id>.in` and writes the solved grids to `/output/<id>.out`.

How it solves, per puzzle:

- Each cell's candidates are a bitmask. Initial domains come from
  longest-chain inequality bounds (a cell below a chain of *k* `<` clues
  is at least *k+1*, and symmetrically from above), with givens pushed
  along the chains, so domains start bound-consistent.
- Queue-driven propagation: a singleton clears its row and column; a
  rising minimum pushes every cell that must be greater, a falling
  maximum pushes every cell that must be smaller. Shrinks that move no
  extreme queue nothing.
- Hidden singles in just the rows/columns that changed, found with
  once/twice bit tricks, iterated to a fixpoint with propagation.
- Branching by weighted degree: cells of a row, column, or inequality
  that wipes a cell out gain weight, and the search branches on the
  cell minimising candidates² / weight, trying values in rising order.

The solver is deterministic and offline; topology tables (peers, units)
are built once per grid size and shared across the batch.
