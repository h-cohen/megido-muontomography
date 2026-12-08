"""E06 tunnel station survey (geometry only).

Modules
-------
mesh      TMESH reader + exact triangle ray tracer (BVH, numpy).
candidates  tunnel floor model, clearance checks, candidate stations.
flux      Guan flux, geometric acceptance, survival S(X).
opacity   per-station sky opacity maps.
coverage  region-of-interest voxels and multi-station coverage metrics.
run_survey  driver: artifacts and figures into runs/E06_survey/.
"""
