## Computational model

We modelled choices and confidence ratings jointly with an action-based model of metacognition (ABM). 
The full derivation and simulations are given in the preregistration; here we summarise the model as fitted. 
The model was fitted to only trials where the rating scale was confidence, the visibility block was not modelled.

### First-order choices

On trial $i$, the dots move in one direction $D_i \in \{-1, 1\}$ with coherence $X_i$. 
The participant's internal evidence is a noisy, possibly biased readout of the signed stimulus,


$$
e_i \sim \mathcal{N}(X_i D_i - \beta,\ \sigma_e),
$$

where $\sigma_e$ is encoding noise and $\beta$ the response bias. 
Rather than comparing this evidence to a fixed criterion, the choice $a_i \in \{-1, 1\}$ 
is made by comparing it to a criterion that varies from trial to trial, 
$c_i \sim \mathcal{N}(0, \sigma_c)$, with $a_i = 1$ if $e_i > c_i$. 
The choice variability $\sigma_c$ allows the executed choice to contradict the evidence. 
Integrating out $e_i$ and $c_i$ gives

$$
P(a_i = 1) = \Phi\!\left(\frac{X_i D_i - \beta}{\sqrt{\sigma_e^2 + \sigma_c^2}}\right). \tag{1}
$$

From choices alone, only $\sigma_e^2 + \sigma_c^2$ is identified.

### Confidence

Confidence is modelled as the rater's probability that the choice was correct. 
The rater has access to a noisy copy of the evidence, $r_i \sim \mathcal{N}(e_i, \sigma_m)$,where $\sigma_m$ is metacognitive noise. 
Assuming equal prior probabilities for the two directions and that the rater does not know the objective coherence (fixed to 1), 
the probability that the dots moved upward is $g\!\left(2 r_i / (\sigma_e^2 + \sigma_m^2)\right)$,  with $g$ the logistic function. 
We approximate $g(x) \approx \Phi(x / 1.7)$, which gives $\Phi\!\left(C r_i / (\sigma_e^2 + \sigma_m^2)\right)$ with $C = 2/1.7$. 
Confidence is this probability for $a_i = 1$ and its complement for $a_i = -1$.

Because the rater knows which choice was made, and the choice depends on the same evidence, 
the rater's expectation of $r_i$ is conditional on the choice. 
With $x_i = (X_i D_i - \beta) / \sqrt{\sigma_e^2 + \sigma_c^2}$ and the inverse Mills ratio $\lambda(z) = \phi(z) / \Phi(z)$,

$$
\mathbb{E}(r_i \mid a_i) = (X_i D_i - \beta) + a_i \, \frac{\sigma_e^2}{\sqrt{\sigma_e^2 + \sigma_c^2}} \, \lambda(a_i x_i).
$$

Integrating the probit over $r_i$, using this conditional mean and the variance $\sigma_e^2 + \sigma_m^2$, gives the expected confidence

$$
p_i =
\begin{cases}
\Phi\big((I_i + S_i)\,K\big) & \text{if } a_i = 1 \\
1 - \Phi\big((I_i + S_i)\,K\big) & \text{if } a_i = -1
\end{cases} \tag{2}
$$

with

$$
I_i = \frac{C\,(X_i D_i - \beta)}{\sigma_e^2 + \sigma_m^2}, \qquad
S_i = a_i \, \frac{C\,\sigma_e^2\,\lambda(a_i x_i)}{\sqrt{\sigma_e^2 + \sigma_c^2}\,(\sigma_e^2 + \sigma_m^2)}, \qquad
K = \frac{1}{\sqrt{1 + C^2 / (\sigma_e^2 + \sigma_m^2)}}.
$$

$I_i$ is the belief about the stimulus based on the evidence alone. $S_i$ is an action prediction error: it is large when the executed choice was unexpected given the evidence, as for errors at high coherence, and close to zero when the choice was expected. $K$ corrects for the integration over $r_i$. The prediction error term is what allows the model to produce error monitoring, i.e. lower confidence for errors at higher coherence (the folded-X pattern). Whether confidence shows this pattern depends on the ratio of $\sigma_e$ to $\sigma_c$. Combining choices and confidence identifies $\sigma_e$, $\sigma_c$ and $\sigma_m$ separately. Equation 2 is an approximation: it uses the conditional mean of $r_i$ but its unconditional variance. The preregistration shows by simulation that it closely matches the exact model.

### Confidence ratings

Ratings $y_i \in [0, 1]$ were modelled with an ordered beta distribution (Kubinec, 2023), which handles ratings of exactly 0 and 1,

$$
y_i \sim \text{OrdBeta}(\mu_i,\ \kappa,\ c_0,\ c_1), \qquad \operatorname{logit}(\mu_i) = \operatorname{logit}(p_i) + b_m,
$$

where $b_m$ is a metacognitive bias that shifts confidence independently of its accuracy, $\kappa$ is the precision of the ratings, and $c_0 < c_1$ are participant-specific cutpoints for ratings of 0 and 1, with an induced Dirichlet(1, 10, 1) prior. Following the second preregistration update, $p_i$ was limited to $[0.001, 0.999]$ for numerical stability.

### Effects of the post-decisional window

Both hypotheses were tested by letting a parameter vary linearly with the sampled interval $T_i$ (in seconds; see Deviations from the preregistration):

$$
\log \sigma_{m,i} = \log \sigma_{m} + \beta_{\sigma_m} T_i, \qquad
\operatorname{logit}(\mu_i) = \operatorname{logit}(p_i) + b_m + \beta_{b_m} T_i .
$$

$\beta_{\sigma_m}$ tests H1 (metacognitive noise) and $\beta_{b_m}$ tests H2 (metacognitive bias). Because $T_i$ was not centred, $\sigma_m$ and $b_m$ refer to $T_i = 0$; we report them at the mean interval of 3.5 s.

### Hierarchical structure and priors

Each participant $s$ has eight parameters,

$$
\boldsymbol{\theta}_s = \big(\tilde\beta,\ \log\sigma_e,\ \log\sigma_c,\ \log\sigma_m,\ b_m,\ \log\kappa,\ \beta_{\sigma_m},\ \beta_{b_m}\big)_s \sim \mathcal{N}\big(\boldsymbol{\mu},\ \operatorname{diag}(\boldsymbol{\tau})\,\boldsymbol{\Omega}\,\operatorname{diag}(\boldsymbol{\tau})\big),
$$

with $\beta = 2\,\operatorname{logit}^{-1}(\tilde\beta) - 1 \in [-1, 1]$. The model was implemented with a non-centred parameterisation and an LKJ(2) prior on the correlation matrix $\boldsymbol{\Omega}$. Following the first preregistration update, the lapse rate on the choices was removed. The priors were:

| Parameter | Group mean $\mu$ | Between-participant SD $\tau$ |
|---|---|---|
| $\tilde\beta$ (choice bias) | $\mathcal{N}(0, 0.5)$ | $\mathcal{N}^+(1, 1)$ |
| $\log\sigma_e$ (encoding noise) | $\mathcal{N}(-2, 2)$ | $\mathcal{N}^+(1, 1)$ |
| $\log\sigma_c$ (choice variability) | $\mathcal{N}(-2, 2)$ | $\mathcal{N}^+(1, 1)$ |
| $\log\sigma_m$ (metacognitive noise, $T = 0$) | $\mathcal{N}(-2, 2)$ | $\mathcal{N}^+(1, 1)$ |
| $b_m$ (metacognitive bias, $T = 0$) | $\mathcal{N}(0, 0.5)$ | $\mathcal{N}^+(1, 1)$ |
| $\log\kappa$ (rating precision) | $\mathcal{N}(2, 2)$ | $\mathcal{N}^+(1, 1)$ |
| $\beta_{\sigma_m}$ (H1) | $\mathcal{N}(0, 0.5)$ | $\mathcal{N}^+(0, 0.5)$ |
| $\beta_{b_m}$ (H2) | $\mathcal{N}(0, 0.5)$ | $\mathcal{N}^+(0, 0.5)$ |

$\mathcal{N}^+$ denotes a normal distribution truncated at 0. Evidence for each hypothesis was quantified with the Savage–Dickey Bayes factor for the group mean, $\text{BF}_{10} = \mathcal{N}(0 \mid 0, 0.5) \,/\, p(\mu_{\beta} = 0 \mid \text{data})$, with the posterior density at 0 estimated by a logspline fit to the posterior draws.
