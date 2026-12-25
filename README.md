# 20-state uniform-stationary counterexample

Author: Cyrus White (whiteshade15) (with Claude, an AI system by Anthropic). Preprint, not peer reviewed.

- `note.pdf`, `note.md`: the note.
- `rates20.json`, `rates21.json`: exact rates. `[i, j, "p/q"]` is the rate from state i to state j. `hint` is only an approximate eigenvalue used as a starting point.
- `reference32_newton.json`: the 32-state network of T. Newton (Zenodo 25101246, CC BY 4.0), for comparison.
- `certA.py`, `certB.py`: verification programs. Run `pip install mpmath`, then `python3 certA.py rates20.json`; and `python3 certB.py rates20.json` (no dependency).

Expected last line for `rates20.json`: `CERTIFIED  R <= 0.989698423538 < 1`

SHA-256 sums are in `SHA256SUMS`.

## Limits

Minimality is not claimed: searches at 19 and 18 states failed, which proves nothing. No independent expert has reviewed the result. The search, the programs and the text were produced by Claude under the direction of Cyrus White (whiteshade15).

## License

[CC BY 4.0](https://creativecommons.org/licenses/by/4.0/) for all files. `reference32_newton.json` is derived from T. Newton, Zenodo 25101246 (CC BY 4.0).
