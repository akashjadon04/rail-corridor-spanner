# Demand-weighted railway corridors

Practice score: 74.2 (5 of 5 practice cities pass the official three tests).

The recipe first builds a connected, redundant geometric spanner of the input peaks, then adds corridors selected by newly covered population per kilometre. It removes expensive edges only when the remaining connected network retains coverage, directness and acceptable peak resilience.

The largest saving came from constrained edge removal, which removed approximately 26–81 km per practice city compared with the unpruned network.

Likely failure mode: cities with dispersed populations or unusually extensive real coverage may need a higher coverage target, and unusually direct real networks may beat the detour threshold.

## Reproduce

Use Python 3.12 and install the pinned requirements. Run `python entry.py city.json network.json`. The input needs only `people` and `peaks` in the challenge format. The program is deterministic and makes no network requests. The included score and preview were produced with the challenge's official scorer and poster generator. The hidden-city result is unknown.
