# regimemix 1.0.1

- Stop accessing or restoring `.Random.seed` in the global environment.
- Use the caller's RNG stream; call `set.seed()` before a model or demo to reproduce a run.

# regimemix 1.0.0

First release of the models developed for the thesis.

- Fit Gaussian Dirichlet process mixtures with exchangeable or time-weighted allocations.
- Estimate finite Gaussian HMMs by EM and fit a truncated HMM with stochastic volatility.
- Simulate regime-switching GARCH returns and summarize state durations across sampled paths.
