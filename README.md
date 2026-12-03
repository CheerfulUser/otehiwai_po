# otehiwai_po

Basic scheduler for telescopes at Ōtehīwai Observatory, Takapo.

## Dynamic scheduler (branch `dynamic`)

A dispatch scheduler for full automation: instead of one plan made in the afternoon, it decides at each moment from
the live weather and the all-sky camera's cloud map which request to observe next, and lets targets of opportunity
interrupt. Two stages, as in the MJO automation plan:

- **Pool** (campus VM, every few minutes): `python -m otehiwai_po.pool --telescope moa --out <dir> [--inbox <dir>]`
  gathers requests from the programme sources (`otehiwai_po/sources/`: LOOK comets, NEOCP via JPL Scout, Fink
  LSST alerts, an inbox folder for any other system) into `pool_<telescope>.json`. Each source is fetched no more
  often than its `poll_s`.
- **Dispatch** (server at MJO): `python -m otehiwai_po.run --telescope moa --pool <dir>/pool_moa.json --viewer <site
  monitor dir> --out <dir> --every 30` writes the decision, the block and the projected rest of the night to
  `dispatch_<telescope>.json`. It advises; an executor reports back in `executor_<telescope>.json`.

Telescope limits and overheads are in `otehiwai_po/data/telescopes.json`, programme settings in
`otehiwai_po/data/programmes.json`, each value with its source. `otehiwai_po.replay` and `development/replay_moa.py`
replay archive nights with the recorded cloud and weather. The original scripts (`otehiwai_po.py`,
`SchedulerMTJOHN.py`, the target builders) are unchanged.
