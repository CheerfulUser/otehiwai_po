# otehiwai_po: dynamic branch

- 2026-12-03 (Ryan: "investigate building a simple dynamic scheduler"; "start with MOA and go with LOOK, NEA alerts,
  and we want to plug into the fink broker"; "make a new branch of the scheduler and rebuild it as needed for
  efficiency and to meet full automation requirements"). Branch `dynamic` (worktree
  /Users/rridden/Documents/work/code/otehiwai_po_dynamic; main's working tree, used by mjo_feeds scheduler_plans.py,
  untouched, including its uncommitted B&C Moon constraint).
- Requirements (MJO telescope requirements doc, Software and All telescopes): schedule every programme dynamically,
  take ToO interrupts without staff (NEOCP, ATels, LOOK Slack, alert brokers); request to first exposure < 5 min;
  closure on wind, humidity, rain from stations, all-sky camera and satellites; schedulers on the campus VM, final
  stage on the MJO server. MOA: elevation limit 19.5 deg, filters V, MOA-R, I, wind 36 km/h.
- Design: package modules observatory (vectorised alt-az grid, Sun, Moon, overheads), request, conditions (weather
  closure; cloud along the line of sight from allskycloud plane maps, forecast clear time via
  allskycloud.motion.forecast_clear_time when installed), dispatch (visibility once per night as cumulative counts;
  decision = lowest priority number then merit p_clear x efficiency x (1 + urgency) / airmass x share; priority 0
  interrupts), sources (look, neo via JPL Scout, fink LSST API poll + alert store, inbox), pool (stage 1), run
  (stage 2, advisory), replay. Weather missing or stale closes; cloud unknown does not hold a block back.
- Speed (2026-11-16, 160 MOA requests): visibility 0.17 s, a decision 0.1 ms, whole-night projection 0.01 s; the
  original astroplan PriorityScheduler 2.7 s for one fixed plan.
- Not yet verified: neo.py parsing of live Scout responses (external requests were blocked by the permission check
  on 2026-12-03); Fink poll uses the request format proven in mjo_feeds. Live cloud input needs mjo_feeds
  live_clouds to write clouds/sky_planes.npz (recent plane maps), not yet added.
- Rain stand-down (Ryan: "use the weather records to find a suitable limit"; "This should be conservative. Ideally we
  want no false opens"; "the minimum standown should be 30 mins"): rain_standdown_s 1800 after the site rain rate (max
  of both nodes) returns to zero = 45 min after the last gauge tip. False open (defined with Ryan): opening with rain at
  either node within 2 min (MOA close time); 17/yr at this setting, never 0 even at 24 h (1/yr) (the node rate stays > 0 for 15 min after a tip, so the old
  rule held 15 min by accident). From rain confirmed by both nodes (1 yr): reopenings hit by rain within 30 min
  94/yr at 15 min, 65 at 30, 57 at 45, 56 at 60; rain starting on an open telescope 59 -> 38/yr; cost 22 dark h/yr.
  Analysis: mtjohn/upgrade_lead/weather/rain_standdown/. Node1 counts false rain in dry wind (25 % confirmed by node2
  below 60 % humidity, median wind 46 km/h); the closure still closes on any main-station rain (safe side).
- Provisional values (to set by programme leads): neo block_s 900, max_unc_fov_fraction 0.5, LOOK filters R only,
  programme shares unset. MOA slew 0.5 deg/s and filter changes 180-240 s are the original
  scheduler's unmeasured values.
- Wind stand-down (Ryan: "wind margin should be 30 mins"): closed until the wind (and gust where limited) has been
  under the limit 30 min (wind_standdown_s 1800); with the rain stand-down, false opens 17 -> 3/yr, openings
  2204 -> 813/yr, 211 dark h/yr (weather/rain_standdown/wind_margin.py). Runner keeps last rain/wind times in its state,
  seeded from the site history.
- Moon (Ryan: "the scheduler should also have moon exclusion zones. for MOA this zone should be large as data quality
  is very bad if moonlight directly enters the dome slit"): observatory.in_slit (Moon above the slit's lower edge,
  within half_width_deg of the slit's vertical plane, measured across it; facing side only) plus min_moon_deg. MOA
  values unset until measured: development/moa_moon_sky.py (2,584 MOA exposures, chip 4: sky rate, non-uniformity,
  Moon geometry from DOMEAZI, camera cloud) running on whetu -> /home/phys/astronomy/rri38/scheduler/moa_moon.
- 2026-11-27 replay (cloudy; before the stand-downs): dynamic 7 LOOK complete with 4 bad exposures, 2/3 ToOs (16 and
  96 min); fixed plan 11 with 122 bad; original 10 with 93 bad. Dynamic lost exposures by restarting blocks and
  thrashed between a ToO and cloud. Fixed (d7f9160): requests keep good exposures across blocks; a block starts only if
  forecast clear for its next exposure. Runner smoke test passes (wind and rain stand-downs, resume after closure).
- 2026-12-04 NEO stream (Ryan: "for neos this is the normal data stream: https://minorplanetcenter.net/iau/NEO/toconfirm_tabular.html"):
  sources/neo.py reads the NEOCP tabular list (one table, spacer rows dropped; RA to 0.1 min, Dec to 1 arcmin),
  keeps V <= 21 and objects seen within max_not_seen_days (2, placeholder), creates each request at its Added/Updated
  time, points at the listed position (Scout ephemeris optional), 2 x 300 s per 15 min block, flagged as needing
  non-sidereal tracking; every fetch archived to cache_dir/neocp_history for replays. Tested on the 2026-12-04 list:
  66 objects, 12 requests.
- 2026-12-04 other changes: MOA science altitude limit 30 deg (alerts down to 19.5), 300 s exposures, dark limit
  -12 deg, repeats within each programme, LSST shadow survey programme, shared MOA fields (credited together), weather
  ends the exposure in progress, forecast gate off. Animations: development/animate_night.py
  (upgrade_lead/scheduler/test_night/moa_scheduler_2026-11-{16,25}.mp4).
- 2026-12-06 exposure times (Ryan: make the simple exposure time calculator correct for the B&C with the FLI detector): exptime.py (snr, exptime, limiting_magnitude from the measured S/N model), telescopes.json 'bc' entry with the detector (gain 1.325, read noise 8.36 e-, 0.696"/px) and per-band zp0, extinction, kappa (noise-equivalent area 4.4-5.1 FWHM^2), median sky and FWHM from 123 Octans frames (mjo_notes instruments/octans/2026-12-06_octans_detection_limits.md); Telescope.exptime(mag, snr, band, sky_mag=, fwhm_arcsec=, airmass=); LOOK uses it at programmes.json look.snr (10, provisional: matches rough_exptime at V 19-20) where the telescope has a model, else rough_exptime. The bc entry has no operating limits yet, so it is not scheduled. i: zero point at airmass 1.2 only, no extinction term.
- 2026-12-08: deployment is an SPCS server publishing one feed per telescope (Ryan). Last-night window requests are a tier after targets of opportunity when clear (3757f43; dispatch.last_night_first).
- 2026-12-08: observing record (history.py): block records carry each programme's successful time (good open-shutter s) and elapsed time; programme time_limit_h / time_limit_start stop scheduling when the allocation runs out (21987b6); Runner --history (default <out>/history.jsonl, shared by the telescopes). Report: python -m otehiwai_po.history <record>.
- 2026-12-09: cloud handover (Ryan: "when under heavy cloud high priority b&c targets should switch to the moa que"). allocate puts a standby copy (MOA exposures) of each B&C request with priority <= allocation.cloud_handover.max_priority (1, provisional: ToOs and Fink) or on its window's last night into MOA's pool; the B&C request carries handover 'moa'. Dispatcher.small_blocked: cloud on the line of sight beyond max_extinction_mag or stopping the B&C reaching the S/N (exptime.plan on the dimmed source) -> MOA's standby copy becomes active and the B&C leaves the request (a running B&C block is aborted). MOA keeps a standby copy usable while it still reaches the S/N through the cloud (Dispatcher.reaches), not only to 0.75 mag. Runners share history.jsonl: History.refresh + Runner.others_done mark a request done when the other telescope completes its visit. Tests 39 pass.
- 2026-12-09: sky flats (7650d1d, fd559ff). Window per filter between the shortest exposure (bright end) and the sky_flats max_exptime_s cap (g 60, r 60, i 30 s: star trails vanish in the median flat); dawn twilight model data/twilight_sky_bc.json for both twilights (model_twilight); flats.capacity plans how many fit with readout and filter changes; flats.best_pointing keeps the nominal 20 deg field unless tonight's cloud map has cloud there; each planned set carries RA/Dec at its start. Open: the 1 s minimum exposure for flats is unmeasured (mjo_notes #38). Tests: 56 pass.
- 2026-12-09: programme IDs MJO-V00 to V09 reserved for testing on virtual telescopes (programmes.json virtual_programme_ids; V marks virtual; not yet assigned). Ryan: "another system will connecting and supplying virtual telemetry" - its interface is the observatory README (status/<tel>/ status file, the night's observation results file).
- 2026-12-09: streams. run.py --source real|sim: status/<tel>/<stream>/ and observations/<tel>/<stream>/; the sim runner writes <out>/<tel>/sim/ with state_<tel>_sim.json, <date>_<tel>_sim_decisions.jsonl and history_sim.jsonl. Cron on whetu runs moa real, moa sim, bc real. Site toggle Real/Simulated (?stream=sim). The simulator still follows the real schedule; it should read schedules/moa/sim/.
- 2026-12-09: the runner follows the telescope. Live telemetry block_id of a queued block makes it current (scheduler's untaken pick dropped unbooked); blocks end on reports (no planned-end completion while telemetry is live); out-of-sequence reports (Runner.loose) booked when complete/aborted, incomplete after result_grace_s; decisions are advice while the telescope reports its block. Reports polled every --poll 5 s between 30 s decisions. Site: reported state beats the presumed weather closure; real telescopes operating beyond limits show a fault (not on the sim stream).
- 2026-12-10: dispatch sim_weather_warnings (programmes.json, now false): the simulated runner ignores rain/wind/humidity limits (cloud still counts) and records weather_warnings false in its schedule; the site then drops the weather banner, presumed closures and the operating-beyond-limits fault on the simulated stream. The real stream always keeps every weather protocol.
- 2026-12-10: observations outside the schedule (unscheduled programmes, unknown programmes, requests no longer in the pool) are booked as blocks in tonight's log (Completed, or Failed with nothing good; one entry per block id, updated by later frames) and the observing record, with their time and darks. Tonight's simulated Orion engineering frame (J2000 83.825 -5.391) added to the simulated log once without recounting its time. Reports carry exptime_standard_s; darks match standard times within dark_match_frac.

- 2026-12-10: the schedule file is the stopping signal. Advice over 60 s old counts as close: otehiwai_po writes valid_until_utc (utc + dispatch advice_max_age_s 60) and the README tells telescopes to stop and close past it; sync_observatory.sh copies schedules every 5 s (was once a minute, which would have made the advice up to ~90 s old); both site schedule views show CLOSE ("scheduler advice over 1 min old") past config advice_stale_after_s 60. Check: site_checks/2026-12-10_advice_stale.

- 2026-12-10: schedule elements dropped on the site while the feed was unstable: a live file momentarily missing made the runner decide at once (stamps saw None as a change) and publish a faulty update (weather unreadable -> close with no weather; telemetry lost; pool or cloud maps mid-write crashed the runner). Now each live read keeps its last good copy (Runner.held, live_conditions held=), staleness still from each file's own time stamp, and a missing file is not a change for the poll. The site pages also hold the shown schedule through a failed read (takeSchedule).

- 2026-12-11: satellite streak physics, contamination flagging, satellite targeting, aurora southern avoidance, and GNS Science GeoNet regional-damage earthquake emergency closure added locally (tests/test_aurora_satellites.py: 8/8 pass; 71 passing across suite):
  (1) otehiwai_po/satellites.py: vectorised python-sgp4 SatrecArray propagator (2-stage 15 s coarse / 1 s fine FoV check, ~22 ms for 17,053 satellites), conical Earth shadow, diffuse-sphere apparent magnitude, and per-PSF-element streak_snr using dwell_s = min(exptime_s, 1.0645 * FWHM / rate_arcsec_s) in each telescope's measured detector model (reduces identically to exptime.snr at rate = 0). Following Ryan ("for satellites the apparent magnitude is the key. If the velocity is such that the brightness of the streak in the exposure is low then that is fine, but we should flag those exposures as possible satellite contamination and record the satellite info"): bright streaks (streak_snr >= dispatch.satellites.avoid_streak_snr = 50, e.g. naked-eye LEOs or slow high-orbit movers) are avoided via a short shutter delay (<= 25 s) or by deferring the candidate; low-brightness streaks (e.g. V ~ 8 LEO constellations at ~1800"/s, streak_snr ~ 5 on B&C and ~ 21 on MOA) proceed and set possible_satellite_contamination = True with crossing satellite metadata on the active block, Next target, tonight's log, individual exposure reports in Runner.ingest, and History records.
  (2) otehiwai_po/sources/satellites.py + programme 'satellite' (MJO-T05) + inbox 'norad_id' expansion: sunlit pass finder scheduling slow/high-orbit satellites as non-sidereal tracked blocks on B&C and fast LEOs (or MOA) as sidereal 'ambush' (point-and-wait) blocks across pass culmination (exclude_norad prevents self-avoidance).
  (3) conditions.py + dispatch.py + run.py: live_conditions reads aurora_state.json (aurora_max_age_s 900); when active, non-ToO targets inside avoid_zone (az 120-240 deg below max_alt_deg, 25-60 deg scaled by intensity and camera top altitude) are excluded and running non-ToO blocks inside the wedge are aborted (priority-0 ToOs exempt when allow_too is true).
  (4) GNS GeoNet earthquake emergency closure and human-approval safety latch (Ryan: "link into gns for earthquake warning to shut all telescopes if there is an event that would cause regional damage"; "good limits, but reactivation needs a human check and approval to make sure all is secure"): live_conditions and weather_open read quake_state.json and quake_latch.json (quake_max_age_s 300, active closures never expire on age) and rank 'earthquake' at priority 0 ahead of rain, wind, humidity, cloud, and aurora on both real and simulated streams; stamps() watches quake_state.json and quake_latch.json so runners wake within <= 5 s to abort any running exposure and issue close_dome ('close the dome: earthquake'); Runner.quake_latch is seeded from quake_latch.json and history/<date>_quake.jsonl and persisted in state_<telescope>.json across restarts, network drops, and 13:00 night rollovers, clearing ONLY when quake_state.json records explicit human sign-off (`last_approval.approved_by` and `approved_utc >= trigger_utc` via `earthquakes.py --approve --by "<Name>"`).
