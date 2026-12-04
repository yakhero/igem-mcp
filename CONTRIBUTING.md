# Contributing

Bug reports from iGEM teams are the most useful thing you can send, especially a
case where this tool disagrees with SnapGene, Benchling or Biopython on a real
sequence. Those disagreements are how three bugs were found before release.

## Reporting a wrong result

Please include the sequence (or the part number), what this tool said, what your
other tool said, and which is correct if you know. A disagreement on a real
construct is worth more than a general report.

Two known differences that are **not** bugs:

- **Type IIS sites near the end of a linear sequence.** Biopython and SnapGene may
  report no cut, because the cut position falls beyond the fragment, while this
  tool still reports the recognition site. That is intentional: a part is screened
  for insertion into a larger construct, where the site will be cut.
- **Missed sites on a plasmid.** If you passed a whole plasmid without
  `circular: true`, a site spanning the sequence's start/end is missed by design.
  Re-run with `circular: true` before reporting it.

## Development

```bash
python3 -m venv .venv && source .venv/bin/activate
pip install -e ".[dev]"
python -m pytest tests/ -q      # 75 tests, offline
python examples/check_live_api.py   # exercises the live Registry API
```

`tests/test_validation.py` holds the tests that check behaviour against sources
outside this project: Biopython's REBASE database, the published pUC19
restriction map, and real Registry parts. Please add to it rather than to the
unit tests when you fix a scientific bug, and state the ground truth in the test's
docstring so the next person can see where the expected value came from.

CI runs the offline suite on Python 3.10-3.13. The live API is probed by a
separate weekly workflow, so an upstream outage never blocks a pull request.

## Scientific changes

Anything touching restriction sites, assembly standards or scars should cite its
source in a comment: a BBF RFC, the Registry's own definitions, or REBASE. The
enzyme table is asserted equal to Biopython's REBASE entries by a test, so a typo
there fails CI.

If iGEM implements server-side sorting (`orderBy`) on the parts endpoint, the
client-side ranking in `registry.py` should be removed rather than kept alongside
it. It exists only because that parameter is currently ignored.

## Scope

This server is deliberately read-only. Submitting parts requires an authenticated
iGEM account, and a tool that writes to the Registry needs a different level of
care than this project currently offers.
