# Confidence as Posterior Over Latent Evidence

This note rewrites the confidence computation so that confidence is a posterior over the latent sensory evidence $x_i$, rather than a direct check that the observed readout is above zero.

## 1. Why this is different

The earlier formulation asked the agent to evaluate something like $P(r_i > 0)$ after the readout was already observed. That is not a meaningful inference problem, because $r_i$ is already known to the agent.

A more principled formulation is to let the agent infer the latent evidence itself:

$$
p(x_i \mid r_i, a_i)
\propto
p(r_i \mid x_i)\,p(a_i \mid x_i)\,p(x_i).
$$

In this view, confidence is a function of the posterior over $x_i$, not a direct readout of the sign of $r_i$.

## 2. Generative story

Let the latent evidence be distributed as

$$
x_i \sim \mathcal{N}(\mu_i,\sigma_e^2),
\qquad
\mu_i = D_i X_i - \beta.
$$

After the action, the evidence is reread with additional noise:

$$
r_i = x_i + \varepsilon_{m,i},
\qquad
\varepsilon_{m,i} \sim \mathcal{N}(0,\sigma_m^2).
$$

The decision process can still be noisy through a criterion variable,

$$
c_i \sim \mathcal{N}(0,\sigma_c^2),
$$

so the action is determined by whether internal evidence exceeds that criterion. Equivalently,

$$
P(a_i = 1 \mid x_i) = \Phi\!\left(\frac{x_i}{\sigma_c}\right).
$$

## 3. Posterior inference

Given the observed action and the noisy metacognitive readout, the agent infers the latent evidence via Bayes' rule:

$$
p(x_i \mid r_i, a_i) \propto p(r_i \mid x_i)\,p(a_i \mid x_i)\,p(x_i).
$$

The posterior given the noisy readout alone is Gaussian:

$$
x_i \mid r_i \sim \mathcal{N}(\mu_{i \mid r},\sigma^2_{i \mid r}),
$$

with

$$
\mu_{i \mid r} = \frac{\sigma_e^2 r_i + \sigma_m^2 \mu_i}{\sigma_e^2 + \sigma_m^2},
\qquad
\sigma^2_{i \mid r} = \frac{\sigma_e^2 \sigma_m^2}{\sigma_e^2 + \sigma_m^2}.
$$

This is the key change. Confidence is no longer a direct evaluation of correctness. Instead, confidence is derived from the posterior over latent evidence.

## 4. Posterior probability that the evidence supports the action

If confidence is defined as the posterior probability that the latent evidence supports the executed action, then for $a_i = 1$ we can write

$$
C_i = P(x_i > 0 \mid r_i, a_i = 1).
$$

After marginalizing over the latent evidence, this becomes

$$
C_i
=
\frac{
\int_{0}^{\infty}
\mathcal{N}(x;\mu_{i \mid r},\sigma^2_{i \mid r})\,
\Phi\!\left(\frac{x}{\sigma_c}\right)
\,dx
}
{
\int_{-\infty}^{\infty}
\mathcal{N}(x;\mu_{i \mid r},\sigma^2_{i \mid r})\,
\Phi\!\left(\frac{x}{\sigma_c}\right)
\,dx
}.
$$

The denominator has the closed form

$$
\Pr(a_i = 1 \mid r_i)
=
\Phi\!\left(\frac{\mu_{i \mid r}}{\sqrt{\sigma^2_{i \mid r} + \sigma_c^2}}\right).
$$

The numerator is a bivariate normal orthant probability. Define

$$
u_i = x_i + \eta_i,
\qquad
\eta_i \sim \mathcal{N}(0,\sigma_c^2),
\qquad
\rho_i = \frac{\sigma_{i \mid r}}{\sqrt{\sigma^2_{i \mid r} + \sigma_c^2}}.
$$

Then

$$
\Pr(x_i > 0,\,u_i > 0 \mid r_i)
=
\bar\Phi_2\!\left(
-\frac{\mu_{i \mid r}}{\sigma_{i \mid r}},
-\frac{\mu_{i \mid r}}{\sqrt{\sigma^2_{i \mid r} + \sigma_c^2}};
\rho_i
\right).
$$

So the fully marginalized confidence expression is

$$
C_i
=
\frac{
\bar\Phi_2\!\left(
-\frac{\mu_{i \mid r}}{\sigma_{i \mid r}},
-\frac{\mu_{i \mid r}}{\sqrt{\sigma^2_{i \mid r} + \sigma_c^2}};
\rho_i
\right)
}
{
\Phi\!\left(\frac{\mu_{i \mid r}}{\sqrt{\sigma^2_{i \mid r} + \sigma_c^2}}\right)
}.
$$

For the opposite action, the same logic gives

$$
C_i = P(x_i < 0 \mid r_i, a_i = -1),
$$

with the corresponding truncation to the negative half-line.

## 5. Why this is better

This formulation is better than using $P(r_i > 0)$ because it makes confidence genuinely inferential. The uncertainty does not come from checking whether the readout itself is positive. The uncertainty comes from reconstructing the hidden evidence that caused both the action and the noisy readout.

That means the agent can be uncertain even though $r_i$ is observed, because the agent still does not know the latent $x_i$ exactly.

## 6. Relationship to the current model

The current model can be summarized as:

$$
	ext{confidence} \rightarrow P(\text{correct} \mid r_i, a_i)
$$

or, in the amended sign-based approximation,

$$
	ext{confidence} \rightarrow P(r_i > 0 \mid a_i).
$$

The posterior-over-evidence version instead says:

$$
	ext{confidence} \rightarrow f\!\left(p(x_i \mid r_i, a_i)\right).
$$

So the main conceptual shift is:

- old: confidence is a probability of correctness;
- sign-based amendment: confidence is a probability about the sign of the readout;
- posterior-over-$x$ amendment: confidence is an inference over the latent evidence itself.

## 7. Short draft wording

If you want a compact sentence for the preregistration, you could write:

> We amend the model so that confidence is not computed as the probability that the observed metacognitive readout is positive. Instead, the agent combines the noisy readout and the observed action to infer the latent sensory evidence, and confidence is a function of the posterior distribution $p(x_i \mid r_i, a_i)$.

## 8. Summary

The posterior-over-$x$ formulation is the cleanest version of the amendment because it avoids the triviality of computing $P(r_i > 0)$ after $r_i$ has already been observed. It also preserves the Bayesian structure of the current model while changing the target of inference from correctness to latent evidence.
