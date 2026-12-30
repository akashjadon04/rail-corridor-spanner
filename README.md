# Demand-weighted railway corridors

Practice score: 69.0, with all five cities passing the official three tests.

The recipe builds a geometric spanner, adds shortcuts by normalized travel improvement per kilometre, and then adds demand-weighted corridors attached to the nearest point on an existing segment. A pruning pass removes expensive edges while preserving coverage, directness and peak resilience.

Likely failure modes include cities with unusually extensive real coverage or unusually direct real networks. The hidden-city result is unknown.

## Reproduce

Use Python 3.12 and install the pinned requirements. Run `python entry.py city.json network.json`. The input needs only `people` and `peaks` in the challenge format. The program is deterministic and makes no network requests. The included score and preview were produced by the challenge's official scorer and poster generator.
