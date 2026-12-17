# PC-90174 · Two obstructions for the augmented EPR model

**Partial result only.** For a fixed graph and a nonzero interior parameter, the full open imaginary-time operator admits error o(t) as t goes to zero from the union of two specified representation classes exactly for bipartite graphs. One class conserves a binary charge, the other consists of nonnegative perfect-matching signatures. Arbitrary independent invertible one-qubit input and output changes are permitted. Even a single edge has a positive first-order error barrier in the second class. We give a separate exact single-edge criterion valid also at large times.

This does not answer BPP membership. In particular, it does not require an algorithm to estimate a trace by approximating the open operator.

Xinglang Zhang (Independent Researcher) and Zhiqing Cui (HKUST), equal contributions.

- [Analytic proof](proof.pdf) and [source](proof.md). External four-terminal input: [Cai and Liu, Theorem 15](https://doi.org/10.4230/LIPIcs.ICALP.2020.23). The necessary direction also follows by recoloring alternating paths.
- [Work log and sources](log.md) and [timestamped research actions](trace/actions.jsonl).

Optional checks from this directory (Python 3.12.3; no optimization flag):

    python3 -B audit.py
    OPENBLAS_NUM_THREADS=1 python3 -B stress.py

The former uses SymPy 1.14.0 for exact controls, including a three-site example with separate complex changes at input and output. The latter uses NumPy 2.5.5 and SciPy 1.18.1 to stress the spectral inequalities, including near the two endpoint parameters. See [output](check_output.txt). The proof does not depend on testing or simulation.

The earlier exploratory trace/loops.py uses NumPy and rational arithmetic. It illustrates an error from dropping loop parity and is not part of the theorem.
