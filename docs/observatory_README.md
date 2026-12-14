# Observatory folder: dynamic schedules and observation results

`whetu:/home/phys/astronomy/rri38/observatory/` is the shared folder between the dynamic scheduler and the observing computers (test run, December 2026, MOA and the B&C). It has two parts:

| Folder | Contents | Written by | Read by |
|---|---|---|---|
| `schedules/<telescope>/<date>_<telescope>_schedule.json` | The scheduler's advice for the telescope, driven by the real stream: what to observe now and the plan for the rest of the night | The scheduler (copied here every minute) | Observing computers, observers |
| `schedules/<telescope>/sim/<date>_<telescope>_schedule.json` | The same advice driven by the simulated stream (where a simulation runs, MOA for now) | The scheduler (copied here every minute) | The simulated telescope |
| `observations/<telescope>/<stream>/<date>_<telescope>_obs.json` | The result of every exposure taken | The observing computer (`real`) or the simulation (`sim`) | The scheduler (every 30 s), that stream's runner |
| `status/<telescope>/<stream>/<date>_<telescope>_status.json` | The telescope's live position and state: the latest only, overwritten | The telescope's control or observing computer (`real`) or the simulation (`sim`) | The scheduler (the dome) and the site monitor (the telescope beam), via a copy every 5 s |

`<telescope>` is `moa` or `bc`. `<stream>` is `real` (the telescope itself) or `sim` (its simulation). Each stream has its own scheduler runner: the simulated one reads only `sim/` reports and status, writes its schedule to `schedules/<telescope>/sim/`, and keeps its own observing record, so simulated time never enters the real one. The site monitor shows either stream (its Real/Simulated toggle). `<date>` is the **local date of the start of the night**: the night of 8-9 December 2026 is `2026-12-08` all night, including after midnight. The date changes at 13:00 local time (NZST or NZDT) every day: the night's date is the local date of the time 13 hours earlier, and the next night's schedule starts at 13:00.

The folder belongs to group physastr and is group-writable. Copies in `schedules/` are overwritten every minute, so do not edit them.

**The schedule is advice only.** Nothing in this chain commands a telescope. The observer or the telescope's own software decides whether to follow it.

## The chain, from requests to results

1. **Requests**, every 5 min (cron on whetu: `mjo_feeds/run_scheduler.sh pool moa,bc`; code `otehiwai_po.pool`).
   - The programme sources are read: LOOK comet list, MPC NEOCP, Fink/LSST alerts, LSST shadow deep-drilling fields, and manual requests.
   - Each target gets exposures in each telescope's filters (MOA R; B&C g, r, i). Times come from the measured detector models, to reach the programme's target S/N.
   - **NEOCP position uncertainty:** an object is offered to a telescope only if its 3σ error region (from JPL Scout), when a block started now would end, falls within the detector with the field margin to spare. That is 41′ on MOA and 11′ on the B&C. As the uncertainty grows, the object moves from the B&C to MOA at the next 5-minute rebuild, and is dropped when it outgrows MOA. Objects Scout does not list go to MOA only.
   - **Allocation:** each target goes to one telescope only. The B&C takes it when it reaches the S/N in every band; anything fainter goes to MOA.
   - Output: `scheduler/live/pool_<telescope>.json`.
2. **Live conditions**, which run all the time:
   - weather from the MJO weather nodes, checked every 5 s and written when a node publishes (about every 40 s);
   - rain risk, every minute;
   - the all-sky camera: a frame every 45 s, arriving on whetu within about a minute. It is turned into a cloud map (opacity 0 to 1 across the sky) and the observer's sky view.
3. **Dispatch**, every 30 s per telescope (cron: `run_scheduler.sh run <telescope>`; code `otehiwai_po.run`).
   - Inputs: the pool, weather, cloud and this night's observation results.
   - It decides what the telescope should do now, under the operating limits: altitude, Moon, Sun, wind, humidity and rain, with a stand-down of 5 min after wind and 30 min after rain.
   - **No live weather:** when the newest record from every weather station is more than 10 min old (`weather_max_age_s`), or there is none, the advice is `close` for every telescope until live weather returns. One station reporting is enough. Darks, taken with the dome closed, may still be advised.
   - **B&C windshield:** while it is up (assumed up until it is automated), the B&C's minimum altitude is 40°. Targets are allocated only to a telescope that can observe them tonight, so targets that stay below 40° go to MOA.
   - **Cloud:** a target may start while the cloud extinction on its line of sight is at most `max_extinction_mag` (0.75 mag for now). Thin cloud is therefore allowed. The block's exposures are recalculated by the exposure time calculator for the source dimmed by the cloud, so they keep their S/N, up to the telescope's longest exposure. Where that cap is reached, the S/N falls short; the block's `cloud_plan` gives the predicted S/N. Once a block starts, it runs to completion through all of its planned exposures unless the target becomes completely clouded out (`abort_extinction_mag`, 3.0 mag / opacity >= 0.94) or a weather or earthquake limit closes the dome; moderate broken cloud, aurora and targets of opportunity govern which block starts next.
   - It plans the rest of the night for a clear sky.
   - Output: the schedule file, `whetu:/home/users/rri38/html/mjo_monitor/schedule/<telescope>/<date>_<telescope>_schedule.json`, which the site monitor shows. Decisions are logged in `scheduler/live/<date>_<telescope>_decisions.jsonl`.
4. **Sync to this folder**, every 5 s (cron: `mjo_feeds/sync_observatory.sh`). The site's `schedule/` is copied into `observatory/schedules/`.
   - The schedule file is the stopping signal. Advice older than 1 min (`utc` more than 60 s ago, i.e. past `valid_until_utc`) counts as `close`: stop, report the cut exposure as `aborted` and close, as for a weather close, until fresh advice arrives.
5. **Observing.** The observing computer reads its schedule file, sets up the block in `block.setup`, and takes the exposures.
6. **Results.** After each exposure, the observing computer appends its result to `observations/<telescope>/<date>_<telescope>_obs.json`. The format is below.
7. **The scheduler reads the results** every 30 s, directly from this folder. Good exposures count toward the visit and toward the programme's time; only good exposures are charged. Bad exposures are queued again. The block ends when every exposure has been reported, when one reports `aborted`, or 10 min after its planned end.
8. **Sync to the site**, every minute (`sync_observatory.sh`). `observatory/observations/` is copied to `whetu:/home/users/rri38/html/mjo_monitor/observations/`. The schedule page lists the results of the running block.
9. **Live status**, throughout. The telescope overwrites its status file with its position and state as often as it likes; every few seconds is ideal. `sync_observatory.sh` copies `observatory/status/` to the site's `status/` every 5 s, and the site monitor draws the telescope's beam from it; the schedule page marks the telescope's position on the all-sky view with a white × while the status is under 2 min old.
   - Older than 2 min: shown as stale.
   - Older than 1 h: not drawn.
   - A telescope with its own feed in the site's `telescope_state.json` uses that instead.

The site monitor shows each telescope's schedule at `https://spcs.canterbury.ac.nz/~rri38/mjo_monitor/schedule.html?tel=moa` (or `?tel=bc`), and from the "Dynamic schedule" button in each telescope's panel.

Typical delays:
- a new request reaches the schedule within 5 min;
- a result is acted on within 30 s of being written;
- a schedule reaches this folder within 5 s of being decided; one older than 1 min counts as `close`.

## Schedule file format

One JSON object, rewritten every 30 s (and at once on a new exposure report or weather record). The file is updated in place, never deleted and recreated, so it is always there to open; a read that lands during an update (a few ms) can get a mix of old and new that does not parse as JSON: read it again a moment later and keep the last good copy meanwhile. Times are ISO UTC (`2026-12-08T09:40:12Z`). MJD fields carry the same times as Modified Julian Dates.

### Top level

| Field | Meaning |
|---|---|
| `utc` | When this decision was made |
| `valid_until_utc` | When this advice expires (`utc` + 60 s, dispatch `advice_max_age_s`). The scheduler rewrites the file every 30 s; past this time the advice counts as `close` |
| `telescope`, `telescope_name` | `moa` or `bc`, and its full name |
| `night` | The night's date (as in the file name) |
| `action` | The advice now: `open_dome` and `close_dome` (the dome sequences, which take the place of the current target until the dome has moved: the telescope's status `shutter` shows the new state, or the move time `dome.move_s` in telescopes.json has passed, one scheduler step while that is unset; the dome opens for dusk flats, or at the start of the observing night without them, closes and opens again with the weather, stays open while science or dawn flats remain, and closes after them before the darks), `start` (begin `block`), `continue` (keep observing `block`), `interrupt` (stop the running block and start `block`, for a target of opportunity), `abort` (stop: cloud on the target), `close` (weather limit; see `reason`), `flats` (take the sky flats in `flats`: the science queue has cleared and it is the dawn window; telescopes with `sky_flats` only), `calibrate` (take the darks in `calibration`: the science queue has cleared, after any flats) or `idle` (nothing observable, or outside the night) |
| `reason` | Why, for `close`, `abort`, `interrupt` and `idle` (text or a list of texts) |
| `then`, `then_reason` | While the dome moves: the advice that follows once it has (e.g. `start` and the target, `flats`, `calibrate`) |
| `dome` | The dome as the scheduler has it: `state` (`open`, `closed`), `moving` ({`to`, `why`} during a move) and `telemetry` (true when the state comes from the telescope's live status) |
| `dome_plan` | The dome moves ahead, in order: `to` (`open` while the dome is, or is going, closed and science or flats are to come, i.e. at the start of the night or when observing begins again after the weather; `closed` while it is open and darks are waiting), `why` and `at_utc` (when, at the earliest) |
| `calibration` | Darks for tonight's completed observations: `status` (`none`, `pending`, `running`, `done`), `active` (the set to take now, while calibrating) and `sets`, one per exposure time of the completed observations: `id` (the block_id to report them under, e.g. `calibration:darks-60s`), `name`, `exptime`, `count` (10), `done` (reported good), `duration_s` and `status`. They start once the science queue has cleared (no block running, none planned), whatever the weather (dome closed); science that turns up first goes ahead and the darks resume after it |
| `flats` | Sky flats (the B&C), taken before the darks: `phase` (`dusk`: between sunset and the start of the observing night, in the night's planned filters; `dawn`: between the end of the observing night and sunrise, in the filters of the completed observations, then the darks), `status` (`none`, `waiting` for the first flat, `running`, `done`, `skipped` with `why`: cloud over every flat field on tonight's latest cloud map, or the telescope closed for the weather), `start_utc` and `end_utc` (the flats' window: while some filter's exposure to the target lies between the shortest exposure, which sets the bright end (the start at dusk, the end at dawn), and that filter's cap, which sets the dark end), `sun_down_utc` (sunset or the night's end, and the night's start or sunrise), `first_flat_utc`, `target_adu` (level above bias), `min_exptime_s`, `max_exptime_s` (per filter: the longest flat, where star trails still vanish from the median flat), `zenith_offset_deg` (nominal), `sky_scale` (per filter, the measured sky over the model once flats report their level), `sequence` (the plan from now: `filter`, `id`, `count`, `start_utc`, `end_utc`, `exptimes_s`, `pointing` (`ra_deg`, `dec_deg` J2000, `alt_deg`, `az_deg`, `zenith_offset_deg`, `at_utc`: where to point the set, at its planned start); filters taken whole, the one whose time ends first first, readout and filter changes included, the highest priority keeping its count when not all fit), while running `pointing` (`alt_deg`, `az_deg`, `ra_deg`, `dec_deg`, `zenith_offset_deg`: on the solar vertical away from the Sun, at the nominal offset unless tonight's cloud map has cloud there, then at the clear offset nearest it within 0-40 deg; it drifts with the Sun), `cloud_opacity`, `cloud_offsets` (the opacity at each offset tried), `cloud_map_utc`, `active` and `exptime_s` (the next flat's exposure), and `sets`, one per filter, highest priority first: `id` (report under it, e.g. `calibration:flats-dawn-r`), `filter`, `count` (wanted), `fits` (reported plus those that fit in the window), `done` (reported good), `usable_utc` (the filter's own window), `max_exptime_s` and `status`. Exposures follow the twilight sky model (`otehiwai_po/data/twilight_sky_bc.json`, the B&C archive's dawn flats for both twilights) until flats report their level, then the measured sky: each flat's level above bias over its exposure gives the rate at its mid-time and the exposure T solves target = R (exp(s T) - 1) / s (`otehiwai_po.flats`), rounded down to the telescope's standard exposure times so the darks stay few. Report each flat with `exptime_s` and `metrics` {`level_adu`: median above bias}. The darks then cover the good flats' exposure times too |
| `block` | The block to observe now (see below), or `null` |
| `queue` | The plan for the rest of the night if it stays clear, in order (see below). The first entry is the next block |
| `conditions` | `open` (weather allows observing), `reasons` (limits reached), `weather` (the weather record used), `sky_utc_s` (time of the cloud map used), `forecast` (whether a clear-sky forecast was available) |
| `sky` | Sun and Moon now (`sun_alt_deg`, `moon_alt_deg`, `moon_az_deg`, `moon_illum`), `night_start_utc` and `night_end_utc` (Sun at the telescope's limit), and the telescope's `limits`: `min_alt_deg`, `science_min_alt_deg`, `max_airmass`, `min_moon_deg`, `moon_slit`, `sun_max_alt_deg`, `closure` (wind, gust, humidity and rain limits) and `clear_opacity` |
| `tonight` | Blocks finished tonight: `id`, `name`, `programme`, `start_mjd`, `end_mjd`, `n_exp`, `n_good`, `open_s` (open-shutter seconds taken), `good_s` (good seconds), `status` and `visits_done`; since 2026-12-09 also `ra_deg`, `dec_deg`, `moving`, `programme_id`, `exposures` (planned), `results` (exposures reported), `reason` (why a failed block stopped), `start_utc`, `end_utc` and `samples` (the conditions at each scheduler step while it ran: `alt_deg`, `az_deg`, `airmass`, `cloud_ext_mag` on the target, `wind_kmh`, `gust_kmh`, `humidity_pct`, `temperature_c`, `moon_sep_deg`, `sun_alt_deg`) |
| `used_s` | Good open-shutter seconds per programme tonight |
| `exposure_results` | The exposure results read tonight, as in the observation file |
| `results_file` | The observation file the scheduler is reading |
| `pool_built_utc` | When the requests were last gathered |
| `programmes` | Programme key to `programme_id` and name |

### `block`: the block to observe now

| Field | Meaning |
|---|---|
| `id` | The block's id (the request id, `<programme>:<target name>`). **Use this as `block_id` in the results** |
| `name`, `programme`, `priority` | Target name, programme key, and priority (0 = target of opportunity) |
| `start_utc`, `end_utc` | When the block started and when it should end (set-up, exposures and readouts) |
| `overhead_s`, `duration_s` | Slew and filter change (s); exposures and readouts (s) |
| `exposures` | The exposures **still to take**, in order, as `[filter, exposure time (s)]`. Number the results 1, 2, ... in this order. Under thin cloud these times are already lengthened (`exp_scale`). Use them, not the clear-sky times in `setup.exposures` |
| `cloud_ext_mag`, `exp_scale`, `cloud_plan` | Cloud extinction on the target when the block started (mag); its open-shutter time over the clear-sky plan; and per band the exposure the calculator set for the dimmed source, with `snr` (predicted), `snr_target`, `basis` (`calculator`, or `factor` = 10^(0.8 × extinction) where there is no detector model) and `limit` (`max` or `trail` where the cap stopped it, so the S/N falls short). `null` in clear sky |
| `pointing`, `pointing_hms` | Field centre `[RA, Dec]` (deg, and as text) when the block also `covers` other targets in the same field |
| `covers`, `covers_names` | Ids and names of other targets inside the same field |
| `alt`, `az` | Altitude and azimuth at the start (deg; azimuth from north through east) |
| `p_clear`, `urgency` | Forecast fraction of the block that stays clear; block length over the time the target remains observable tonight |
| `results` | The results reported so far for this block |
| `jumped_utc` | Set when an alert or target of opportunity jumped the queue |
| `setup` | Everything needed to set up the observation (below) |

### `setup`: the settings for a target (in `block` and in every `queue` entry)

| Field | Meaning |
|---|---|
| `id`, `name` | As above |
| `programme`, `programme_id`, `programme_name` | Programme key, test ID (MJO-T00 manual requests, T01 NEOCP, T02 LOOK, T03 Fink alerts, T04 LSST shadow, T05 satellites, T06 NEOfixer asteroids; MJO-E00 engineering, never scheduled; MJO-C00 calibration; MJO-V00 to V09 reserved for testing on virtual telescopes), and name |
| `priority`, `too` | Priority; `true` for a target of opportunity |
| `ra_deg`, `dec_deg`, `ra_hms`, `dec_dms`, `equinox` | Position (J2000; for a moving target, at the start) |
| `moving`, `rate_ra_arcsec_s`, `rate_ra_cosdec_arcsec_s`, `rate_dec_arcsec_s`, `rate_arcsec_s` | Moving target and its rates in arcsec/s: `rate_ra_arcsec_s` is coordinate `dRA/dt` (no `cos Dec`, direct input to equatorial drives such as B&C Teljoy `TraRA`); `rate_ra_cosdec_arcsec_s` is plane-of-sky `dRA/dt * cos Dec`; `rate_dec_arcsec_s` is `dDec/dt` (Teljoy `TraDEC`; coordinate and sky rates are identical in Dec); `rate_arcsec_s` is total sky speed (legacy `rate_ra_arcsec_min`, `rate_dec_arcsec_min` kept in arcsec/min on the sky) |
| `magnitude` | Source magnitude used for the exposure times (`null` for depth-based fields) |
| `exposures` | The exposure plan by filter: `filter`, `exptime` (s), `count`, `snr` (predicted), `snr_target`, `basis` (`model`, `depth` or `rough`), `limit` (a cap that applied: `max`, `trail` or `min`) |
| `n_exp`, `exp_done` | Exposures in a visit; good exposures already taken in a visit cut short |
| `duration_s` | Exposures and readouts of the remaining exposures (s) |
| `visits_left`, `cadence_s` | Visits still wanted tonight; seconds between visits |
| `allocation` | `telescope`; `reason`, the full reason this telescope has the target; and `reason_short`, a short version for display, for example `MOA only`, `bright enough for B&C` or `B&C short of S/N` |
| `alt_deg`, `az_deg`, `airmass`, `moon_sep_deg` | At the start (deg) |
| `cloud_table` | The exposure per band at cloud extinctions of 0, 0.25, 0.5, 0.75, 1, 1.5 and 2 mag, as `[mag, {band: {exptime, snr, snr_target, basis, limit}}]`, from the exposure time calculator. Interpolate at the cloud on the target's line of sight to get its exposures under that cloud |
| `source`, `links` | Where the request came from, and links to its public pages (`label`, `url`): MPC NEOCP and JPL Scout for NEOCP objects, the JPL small-body database and the LOOK list for LOOK targets, the Fink LSST portal for alerts, and Rubin's deep-drilling field page for the LSST shadow |
| `window_end_utc`, `last_night` | End of the target's observing window; `true` if tonight is its last night |

### `queue` entries

`id`, `name`, `programme`, `priority`, `start_utc`, `end_utc` (planned, assuming clear sky), `start_mjd`, `end_mjd`, `setup` (as above) and `jumped_utc`. The plan changes with cloud, weather and new requests. Follow `block` and `action`, not the queue.

## Observation file format (what the observing computer writes)

One file per telescope per night: `observations/<telescope>/<date>_<telescope>_obs.json`, with `<date>` the night's date as in the schedule file name.

```json
{
 "telescope": "moa",
 "night": "2026-12-08",
 "exposures": [
  {"block_id": "look:C/2022 E3", "exposure": 1, "status": "good", "reason": null,
   "filter": "R", "exptime_s": 259, "start_utc": "2026-12-08T09:41:30Z", "end_utc": "2026-12-08T09:45:49Z",
   "file": "MOA_20261208_0001.fits", "metrics": {"fwhm_arcsec": 2.1, "sky_adu": 1450}},
  {"block_id": "neo:C46XY11", "exposure": 1, "status": "bad", "reason": "cloud",
   "filter": "R", "exptime_s": 10, "start_utc": "2026-12-08T09:50:02Z", "end_utc": "2026-12-08T09:50:12Z",
   "file": "MOA_20261208_0002.fits", "metrics": {}}
 ]
}
```

| Field | Required | Meaning |
|---|---|---|
| `block_id` | Yes | `block.id` from the schedule file |
| `exposure` | Yes | 1-based number of the exposure within the block, in the order of `block.exposures` |
| `status` | Yes | `good` (usable), `bad` (taken but not usable: cloud, tracking, focus, ...) or `aborted` (the block was stopped at this exposure) |
| `reason` | No | Why an exposure is bad or the block aborted |
| `filter`, `exptime_s` | No | As taken (`exptime_s` is used for the programme's time; the planned time otherwise) |
| `start_utc`, `end_utc` | No | Exposure start and end, ISO UTC |
| `file` | No | Frame name or path |
| `metrics` | No | Numbers, for example `fwhm_arcsec`, `sky_adu`, `snr`, `zeropoint` |
| `name`, `ra_deg`, `dec_deg` | No | The target's name and position (J2000 deg). For an observation outside the schedule they become its record's target, shown under Completed |

How to write it:
- **Append:** after each exposure, add an entry to `exposures`. Never change or remove earlier entries. The scheduler reads each entry once, keyed by `block_id`, `exposure` and `end_utc`.
- **Write it whole, then rename:** write `<file>.tmp` and then rename it over `<file>`, so the scheduler never reads half a file. An unreadable file is retried at the next step.
- **Invalid entries:** an entry missing a required field, or with any other status, is reported in the scheduler's log and skipped.
- **Writing from whetu:** `python -m otehiwai_po.results --root /home/phys/astronomy/rri38/observatory/observations --telescope moa --block 'look:C/2022 E3' --exposure 1 --status good --filter R --exptime 259 --file MOA_0001.fits --metric fwhm_arcsec=2.1`, run in the otehiwai_po clone. From Python it is `otehiwai_po.results.write_result(...)`, which appends under a lock.

**Engineering observations (MJO-E00).** Frames taken outside the schedule for engineering (focus runs, pointing tests and so on) go in the same file, with a `block_id` of `engineering:<label>` (for example `engineering:focus-run`), numbered 1, 2, ... within that label. They are never scheduled. Their good exposure time is booked to MJO-E00 in the observing record and the night's totals, and kept out of the balance of time between the science programmes.

What the scheduler does with results:
- Each good exposure counts toward the visit, and its exposure time toward the programme's time.
- A visit counts as done when all its exposures are good.
- Bad exposures are taken again in a later block.
- An `aborted` result ends the block at once.
- Results for another queued block (observed out of sequence) are kept for that block: once every remaining exposure is reported, or one is `aborted`, the block is booked (done or aborted) and leaves the queue for the site's Completed or Failed list; with no further report for `result_grace_s` it is booked as incomplete. They do not change the running block.
- While the telescope's status is live, a block ends on its reports, never at its planned end. A block the scheduler advised that the telescope never takes up is dropped unbooked after its planned end.

## Status file format (what the telescope writes)

One file per telescope per night, `status/<telescope>/<date>_<telescope>_status.json`, holding the latest state only. Rewrite it whole each time: write `<file>.tmp`, then rename it over `<file>`.

```json
{"telescope": "moa", "utc": "2026-12-08T10:02:25Z", "alt_deg": 55.0, "az_deg": 120.0,
 "ra_deg": 9.45, "dec_deg": -44.02, "status": "tracking", "shutter": "open", "condition": "nominal",
 "current_target": "ELAIS-S1 DDF", "block_id": "lsst_shadow:ELAIS-S1 DDF", "filter": "R", "exposing": true}
```

| Field | Required | Meaning |
|---|---|---|
| `utc` | Yes | When this state was read (ISO UTC). The site judges staleness from it |
| `alt_deg`, `az_deg` | Yes | Where the telescope points (deg; azimuth from north through east). The beam is drawn along this |
| `status` | No | Free text shown in the site's telescope list, for example `tracking`, `slewing`, `parked`, `idle`. A status containing `closed` hides the beam. The telescope's own state always takes priority over the site's weather presumption; a real telescope operating (shutter open, or not closed or parked) while the weather is beyond its limits is shown in the fault state as a warning |
| `shutter` | No | `open` or `closed`. Draws the dome slit; without it, open unless closed |
| `condition` | No | `nominal`, `weather` (closed for weather) or `fault` (the beam is drawn through the terrain and flagged) |
| `closure_reason` | No | With `condition: weather`, the reason(s), for example `["wind"]` |
| `current_target`, `block_id` | No | What it is observing (`block_id` as in the schedule). A live `block_id` of a queued block makes that block the scheduler's current target, whatever it advised; while the telescope reports it, the scheduler's other advice (abort, interrupt) is advice only and the block ends on its reports. A `current_target` outside the schedule shows as the current target on the site |
| `ra_deg`, `dec_deg`, `filter`, `exposing` | No | Pointing (J2000), filter in the beam, whether the shutter is open for an exposure |

## Example: one MOA target, from schedule to result

From MOA's schedule on the night of 2026-12-08: the LSST shadow pointing on the ELAIS-S1 deep-drilling field. Fields are trimmed to those used to set up and report.

**1. The schedule says what to do.** In `schedules/moa/2026-12-08_moa_schedule.json` at 09:49:39 UTC:

```json
{
 "action": "continue",
 "block": {
  "id": "lsst_shadow:ELAIS-S1 DDF",
  "name": "ELAIS-S1 DDF",
  "start_utc": "2026-12-08T09:47:09Z",
  "end_utc": "2026-12-08T10:01:36Z",
  "overhead_s": 39.4,
  "duration_s": 828.0,
  "exposures": [["R", 196.0], ["R", 196.0], ["R", 196.0]],
  "setup": {
   "programme_id": "MJO-T04",
   "programme_name": "LSST shadow survey (deep-drilling fields)",
   "ra_hms": "00:37:48.0", "dec_dms": "-44:01:12", "equinox": "J2000",
   "moving": false,
   "magnitude": null,
   "exposures": [{"filter": "R", "exptime": 196, "count": 3, "snr": 5.01, "snr_target": 5.0, "basis": "depth"}],
   "allocation": {"telescope": "moa", "reason": "only moa can take it"},
   "alt_deg": 72.0, "az_deg": 261.6, "airmass": 1.05, "moon_sep_deg": 93.1
  }
 }
}
```

**2. Set up and observe.**
- Point MOA at RA 00:37:48.0, Dec −44:01:12 (J2000); it is not a moving target.
- Take three 196 s exposures in MOA R.
- Its magnitude is `null` and its basis is `depth`: the times reach S/N 5 at the programme's depth (R 22), not on a particular source.
- The block began at 09:47:09 UTC, when the action was `start`, and should end by 10:01:36 UTC: 39 s of slew, then 828 s of exposures and readouts (3 × (196 + 80) s).
- While the action stays `continue`, keep going. If it turns to `abort` (cloud on the field), `interrupt` (a target of opportunity) or `close` (weather), or the file goes over 1 min old (past `valid_until_utc`), stop and report the exposure that was cut short as `aborted`.

**3. Report each exposure.** After each frame, append it to `observations/moa/2026-12-08_moa_obs.json`, writing the file whole and renaming it into place. Here the first and third frames are good, and the second is hit by cloud:

```json
{
 "telescope": "moa",
 "night": "2026-12-08",
 "exposures": [
  {"block_id": "lsst_shadow:ELAIS-S1 DDF", "exposure": 1, "status": "good", "filter": "R", "exptime_s": 196,
   "start_utc": "2026-12-08T09:47:50Z", "end_utc": "2026-12-08T09:51:06Z", "file": "MOA_20261208_0012.fits",
   "metrics": {"fwhm_arcsec": 2.3, "sky_adu": 1380}},
  {"block_id": "lsst_shadow:ELAIS-S1 DDF", "exposure": 2, "status": "bad", "reason": "cloud", "filter": "R", "exptime_s": 196,
   "start_utc": "2026-12-08T09:52:26Z", "end_utc": "2026-12-08T09:55:42Z", "file": "MOA_20261208_0013.fits", "metrics": {}},
  {"block_id": "lsst_shadow:ELAIS-S1 DDF", "exposure": 3, "status": "good", "filter": "R", "exptime_s": 196,
   "start_utc": "2026-12-08T09:57:02Z", "end_utc": "2026-12-08T10:00:18Z", "file": "MOA_20261208_0014.fits",
   "metrics": {"fwhm_arcsec": 2.2, "sky_adu": 1400}}
 ]
}
```

**4. What the scheduler then does.**
- Within 30 s of the third result, the block ends: all three exposures are reported.
- 392 s of good time (2 × 196 s) goes to MJO-T04.
- The visit is not yet complete: it needs three good exposures. So the field comes back later in the night for its one missing exposure, and its `setup.exp_done` shows 2.
- The results appear on the schedule page under the current target until the block ends, and in the site's `observations/` folder within a minute.

## Code and settings

| What | Where |
|---|---|
| Scheduler | `otehiwai_po`, branch `dynamic` (whetu clone `/home/phys/astronomy/rri38/code/otehiwai_po`) |
| Operating limits, filters, overheads | `otehiwai_po/data/telescopes.json` |
| Programmes, S/N targets, allocation, weights, stand-downs | `otehiwai_po/data/programmes.json` |
| Cron launchers and the sync | `mjo_feeds` (`run_scheduler.sh`, `sync_observatory.sh`) |
| Logs | `whetu:/home/phys/astronomy/rri38/web/feeds_logs/` (`scheduler_<telescope>.log`, `sync_observatory.log`) |
| Notes | mjo_notes `telescopes/moa_1.8m/operations/2026-12-03_dynamic_scheduler.md` |
