# Demand-weighted railway corridors

Practice score: 60.0, with all five cities passing the official three tests.

The recipe estimates local population concentration to set its coverage target, builds a geometric spanner, adds shortcuts by normalized travel improvement per kilometre, and then adds demand-weighted corridors attached to the nearest point on an existing segment. A pruning and straightening pass removes expensive edges while preserving coverage, directness and peak resilience.

Likely failure modes include cities with unusually extensive real coverage or unusually direct real networks. The hidden-city result is unknown.

## Reproduce

Use Python 3.12 and install the pinned requirements. Run `python entry.py city.json network.json`. The input needs only `people` and `peaks` in the challenge format. The program is deterministic and makes no network requests. The included score and preview were produced by the challenge's official scorer and poster generator.

The coverage target decreases more rapidly as population concentration falls. Numerical libraries are limited to one thread for predictable runtime.

The solver also refines non-peak junction positions toward geometric medians while maintaining its population-coverage floor. All steps are deterministic.

The redundancy pass permits up to 2.7% of track to strand peaks after a break, allowing shorter routes. Hidden-city cut thresholds remain unknown.

Off-axis junction moves and three-way Steiner junctions reduce track length while checking coverage, directness and peak resilience. The coverage target varies with local population concentration.

A final pruning pass bounds its permitted increase in mean detour to 0.005 before a last coordinate refinement. Two complete practice runs produced identical networks.

## Contest submission notes

Practice score: 60.0, with all five cities passing on two identical runs.
The solver builds a peak spanner and adds population-weighted corridors. It then shortens junctions and prunes links under coverage, detour and resilience constraints.
The final bounded pruning pass reduced Warsaw's score from 89.0 to 88.4 and Berlin's from 40.0 to 39.8.
Unseen cities with unusually extensive real coverage or unusually direct real networks may fail the thresholds.

The final growth pass uses a smaller coverage buffer before the same coverage-preserving pruning and refinement. Two complete runs produced identical network files across all five practice cities. The final hidden-city score remains unknown.

## Submission summary

Practice score 60.0, passing all three tests in five cities on two identical runs.
Build a geometric peak network, then add demand-weighted corridors to cover residents. Refine junctions and prune links while checking coverage, directness and resilience.
The smaller growth coverage buffer allowed a shorter final network, especially in Vienna.
It may fail in cities where the real railway has unusually high coverage or directness, or where the estimated coverage target is too low.
