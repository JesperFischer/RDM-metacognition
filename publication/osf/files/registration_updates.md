# Registration updates (OSF schema responses)

Source: https://osf.io/vjqhp (downloaded 2026-12-12)

## Original registration (created 2026-03-18, approved)

### Justification

(none)

### Summary field

This is pre-registration contains three sections. First, an overview of Perceptual decision making with confidence rating is presented, together with the rationale for the development of the computational model that is derived in part 2. Second is the derivation of the computational model. Here we present simulations to understand the parameters of the model, but also show empirical fit to our pilot data. Furthermore, we showcase through simulations how the sequential sampling might unfold for different levels of effects.

Below is an attached HTML and PDF which contains the whole pre-registration. Additionally, we have attached our Hierarchical Bayesian model that will test our main hypothesis that we use to conduct Sequential Sampling.

## Update 1 (created 2026-03-25, approved)

### Justification

In this update to the pre-registration, we report three changes.

First, we identified a bug in the experimental code.
Specifically, the "DotLife" variable was staircased at a coherence level of 0.9 instead of the intended 0.3.
This error occurred due to an overwritten variable and has now been corrected.
We believe this bug is partly responsible for the issue described in the second update.

Second, we now exclude trials with the most extreme coherence values for participants whose performance drops substantially on these trials.
We suspect that this pattern is partly driven by the bug described above.
Staircasing "DotLife" at a high coherence level (0.9) made these trials easier than intended, which in turn caused the staircase procedure to reduce "DotLife"" to compensate for the increased ease.
This combination of low "DotLife" and high coherence, may have induced perceptual artifacts similar to the reverse-phi illusion, potentially leading to responses that look like guessing, but at coherence levels where accuracy should be close to perfect.
As this is a very different perceptual process we decided to exclude these trials.


Third, we were unable to achieve convergence of our hierarchical Bayesian model for the initial 15 participants using our original sampler settings and contingency steps.
To proceed with evaluating our stopping criteria, we removed the lapse-rate parameter from the model.
The main issue appeared to be a strong trade-off between the lapse-rate and the noise parameters governing choice ($sigma_e$ and $sigma_k$), which prevented stable estimation.
Removing the lapse-rate resolved the convergence issues. Therefore, we add removal of the lapse-rate as an explicit contingency step for achieving convergence in our future testing.

### Summary field

This is pre-registration contains three sections. First, an overview of Perceptual decision making with confidence rating is presented, together with the rationale for the development of the computational model that is derived in part 2. Second is the derivation of the computational model. Here we present simulations to understand the parameters of the model, but also show empirical fit to our pilot data. Furthermore, we showcase through simulations how the sequential sampling might unfold for different levels of effects.

Below is an attached HTML and PDF which contains the whole pre-registration. Additionally, we have attached our Hierarchical Bayesian model that will test our main hypothesis that we use to conduct Sequential Sampling. 

Note. We have updated the pre-registration after the initial sample of 15 subjects was collected. Specifically, we fixed a bug in the experimental code, expanded exclusion criterion to include trials that undoubtably terms from motion illusion. Lastly, we updated our "Contingency Procedures" to include a model where we have removed the lapse rate on the first order decisions.

## Update 2 (created 2026-04-14, approved)

### Justification

In this additional update (second) to the pre-registration, we report a single modification to the model. After successfully fitting data from participants 15 through 25, we encountered convergence issues when extending the hierarchical Bayesian model to 30 participants using our existing sampler settings and updated contingency procedures. Specifically, we observed a couple of divergent transitions.

Upon investigation, we identified numerical instability in the latent mean of the confidence ratings as a likely source of the problem. In particular, values approaching the boundaries (0 or 1) induced regions of high curvature in the posterior distribution, which in turn led to the observed divergences.

To mitigate this issue, we introduced a constraint on the latent confidence mean, ensuring it remains within a bounded interval away from the extremes. Concretely, we modified the Stan model to clamp the latent confidence mean to the interval [0.001, 0.999] immediately after its computation, this addition to the Stan model was implemented as follows just after the confidence mean computation:

if (theta_conf[n] > 0.999) {
  theta_conf[n] = 0.999;
} else if (theta_conf[n] < 0.001) {
  theta_conf[n] = 0.001;
}

This type of adjustment of numerical stabilization technique is sometimes used in Bayesian modeling, to prevent underflow or overflow and to avoid pathological posterior geometries near the boundaries of constrained parameters. Importantly, this modification does not alter the substantive interpretation of the model, but ensures stable and reliable inference.

### Summary field

This is pre-registration contains three sections. First, an overview of Perceptual decision making with confidence rating is presented, together with the rationale for the development of the computational model that is derived in part 2. Second is the derivation of the computational model. Here we present simulations to understand the parameters of the model, but also show empirical fit to our pilot data. Furthermore, we showcase through simulations how the sequential sampling might unfold for different levels of effects.

Below is an attached HTML and PDF which contains the whole pre-registration. Additionally, we have attached our Hierarchical Bayesian model that will test our main hypothesis that we use to conduct Sequential Sampling. 

Note. We have updated the pre-registration after the initial sample of 15 subjects was collected. Specifically, we fixed a bug in the experimental code, expanded exclusion criterion to include trials that undoubtably terms from motion illusion. Lastly, we updated our "Contingency Procedures" to include a model where we have removed the lapse rate on the first order decisions.

2. Note. We have updated the pre-registration after the sample size increased to 30 subjects. Specifically, we added a clamp on the latent confidence mean computation to increase numerical stability.

