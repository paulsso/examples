# radar-engineering — notes from the notebook author (radar.py, not changed)
N-1 radar.py imports optimize, special and stats more than once (cosmetic): hoist to one line.
N-2 Random functions called with rng=None reseed with 0 every call, so repeated calls give identical noise. Document clearly (or create one module-level default generator) — keep printed outputs identical.
N-3 ambiguity_function's default Doppler grid doesn't land on multiples of the PRF; pulse-train cuts need explicit n_doppler (notebook uses 4000). Document.
N-4 db20(0) raises a NumPy divide-by-zero warning; consider a floor (e.g. np.maximum(|x|, tiny)) or document.
N-5 No Weibull exceedance function (only weibull_threshold_ratio); the ch09 notebook computes the tail inline. Optional: add weibull_exceedance(t_over_mean, shape) next to k_clutter_exceedance and use it in the notebook.
