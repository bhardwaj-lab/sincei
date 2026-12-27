from __future__ import annotations

import copy
from enum import Enum
from typing import Any, ClassVar

import numpy as np
import torch
import torch.distributions as td


class GLMFamily(str, Enum):
    gaussian = "gaussian"
    poisson = "poisson"
    negative_binomial = "negative_binomial"
    bernoulli = "bernoulli"
    beta = "beta"
    gamma = "gamma"
    lognormal = "lognormal"
    beta_sigmoid = "beta_sigmoid"
    gamma_logshape = "gamma_logshape"

    def distribution(self) -> type[ExponentialFamily]:
        return {
            GLMFamily.gaussian: Gaussian,
            GLMFamily.poisson: Poisson,
            GLMFamily.negative_binomial: NegativeBinomial,
            GLMFamily.bernoulli: Bernoulli,
            GLMFamily.beta: Beta,
            GLMFamily.gamma: Gamma,
            GLMFamily.lognormal: LogNormal,
            GLMFamily.beta_sigmoid: BetaSigmoid,
            GLMFamily.gamma_logshape: GammaLogShape,
        }[self]


EULER_GAMMA = 0.5772156649015329


def inverse_digamma(y: torch.Tensor, n_iter: int = 8) -> torch.Tensor:
    """Vectorised inverse digamma (Minka, 2000): asymptotic init + Newton steps."""
    x = torch.where(y >= -2.22, torch.exp(y) + 0.5, -1.0 / (y + EULER_GAMMA))
    for _ in range(n_iter):
        x = (x - (torch.digamma(x) - y) / torch.polygamma(1, x)).clamp_min(1e-12)
    return x


class ExponentialFamily:
    r"""Exponential family distribution for GLM-PCA.

    A subclass can be created with the following ingredients:

    1. The probability distribution, parametrized in either of the two following ways:

       - ``torch_distribution(theta)``: which returns a ``torch.distributions`` object
         parametrised by theta (preferred: exact log-likelihood incl. base measure,
         nothing to derive), or
       - The following methods, defined based on the distribution of choice
         (same notation as in Mourragui et al, 2023):

         - "sufficient_statistics" (:math:`T`)
         - "natural_parametrization" (:math:`\eta`)
         - "log_partition" (:math:`A`)
         - "base_measure" can be added for the sake of completeness, but is not
           necessary for running GLM-PCA.

    2. invert_g, the parametrisation of element-wise saturated parameters from
       input data (:math:`g^{-1}`)

    3. Optional: per-feature nuisance parameters (e.g. dispersion) listed in
       ``nuisance_params`` and estimated from streamed column sums
       (``family_statistics`` / ``initialize_family_parameters_from_statistics``).

    Convention: any 1-D tensor in ``family_params`` holds one value per feature,
    which lets the driver subset features generically (``subset_features``).

    The log-likelihood and exponential term are defined directly from the
    aforementionned methods, using the Exponential family distribution formula.
    """

    family_name: str = "base"
    default_params: ClassVar[dict[str, Any]] = {}
    nuisance_params: tuple[str, ...] = ()

    def __init__(
        self, family_params: dict[str, Any] | None = None, **kwargs: object
    ) -> None:
        self.family_params = {**self.default_params, **(family_params or {}), **kwargs}

    # ---- probability distribution------------------------------
    def torch_distribution(self, theta: torch.Tensor) -> td.Distribution:
        raise NotImplementedError

    def sufficient_statistics(self, X: torch.Tensor) -> torch.Tensor:
        return X

    def natural_parametrization(self, theta: torch.Tensor) -> torch.Tensor:
        return theta

    def log_partition(self, theta: torch.Tensor) -> torch.Tensor:
        raise NotImplementedError

    def base_measure(self, X: torch.Tensor) -> torch.Tensor:
        return NotImplementedError

    def clip_data(self, X: torch.Tensor) -> torch.Tensor:
        """Maps data into the support of the distribution (identity by default)."""
        return X

    def invert_g(self, X: torch.Tensor) -> torch.Tensor:
        return X

    def log_likelihood(self, X: torch.Tensor, theta: torch.Tensor) -> torch.Tensor:
        """Log-likelihood summed over all entries."""
        X = self.clip_data(X)
        if type(self).torch_distribution is not ExponentialFamily.torch_distribution:
            return self.torch_distribution(theta).log_prob(X).sum()
        T, eta = self.sufficient_statistics(X), self.natural_parametrization(theta)
        exp_term = (T * eta).sum(0) if T.dim() > X.dim() else T * eta
        return (exp_term - self.log_partition(theta)).sum()

    def fit_nll(self, X: torch.Tensor, theta: torch.Tensor) -> torch.Tensor:
        """Negative ``log_likelihood``, up to terms constant in theta
        Used for fitting; override where the constant is costly."""
        return -self.log_likelihood(X, theta)

    # ---- per-feature parameters -------------------------------------------------
    def _param(self, name: str, like: torch.Tensor) -> torch.Tensor:
        return torch.as_tensor(self.family_params[name]).to(like)

    def to(
        self, device: torch.device | str, dtype: torch.dtype | None = None
    ) -> ExponentialFamily:
        self.family_params = {
            k: v.to(device, dtype if v.is_floating_point() else None)
            if isinstance(v, torch.Tensor)
            else v
            for k, v in self.family_params.items()
        }
        return self

    def load_family_params_to_gpu(self, device: torch.device) -> None:
        self.to(device)

    def subset_features(self, idx: torch.Tensor) -> ExponentialFamily:
        """Shallow copy with every 1-D (per-feature) parameter indexed by ``idx``
        (a feature subset, or one feature index per non-zero entry)."""
        new = copy.copy(self)
        new.family_params = {
            k: v[idx] if isinstance(v, torch.Tensor) and v.dim() == 1 else v
            for k, v in self.family_params.items()
        }
        return new

    # ---- streaming nuisance-parameter estimation --------------------------------
    def needs_family_statistics(self) -> bool:
        return any(k not in self.family_params for k in self.nuisance_params)

    def family_statistics(self, X: torch.Tensor) -> dict[str, torch.Tensor]:
        """Per-feature column sums of a chunk (summed over chunks by the caller)."""
        return {}

    def initialize_family_parameters_from_statistics(
        self, stats: dict[str, torch.Tensor], n: int, mean_inv_sf: float = 1.0
    ) -> None:
        """Sets nuisance parameters from accumulated column sums over ``n`` rows."""

    def initialize_family_parameters(self, X: torch.Tensor) -> None:
        if self.needs_family_statistics():
            self.initialize_family_parameters_from_statistics(
                self.family_statistics(X), X.shape[0]
            )


# ======================================================================================
class Gaussian(ExponentialFamily):
    """Unit-variance Gaussian (SD=1). Here, GLM-PCA reduces to PCA.

    Expected input: matrix with real, continuous entries, scaled (eg. z-scores)

    family_params: None
    """

    family_name = "gaussian"

    def torch_distribution(self, theta: torch.Tensor) -> td.Distribution:
        return td.Normal(theta, 1.0, validate_args=False)


class Bernoulli(ExponentialFamily):
    """Bernoulli distribution.

    Expected input: matrix of 0/1s, where each entry is considered "observed",
    alternatively, a matrix of proportions which is considered success probability.
    Note that in the later case, a "weights" matrix must be provided, which resolves to
    binomial likelihood.

    family_params:
        - ``max_val``: truncation m of the infinite saturated parameters.
            Empirically, values above 10 yield similar results.
    """

    family_name = "bernoulli"
    default_params: ClassVar[dict[str, Any]] = {"max_val": 5}

    def torch_distribution(self, theta: torch.Tensor) -> td.Distribution:
        return td.Bernoulli(logits=theta, validate_args=False)

    def invert_g(self, X: torch.Tensor) -> torch.Tensor:
        m = self.family_params["max_val"]
        eps = 1.0 / (1.0 + np.exp(m))
        return torch.logit(X.clamp(eps, 1 - eps)).clamp(-m, m)


class Poisson(ExponentialFamily):
    """Poisson. theta = log(rate).

    Expected input: matrix with non-negative integers.
    (Note: continuous input results in pseudo-likelihood)

    family_params:
        - ``min_val``: replaces 0 before the log; a
            truncation like Bernoulli's ``max_val`` (M = -log min_val)
    """

    family_name = "poisson"
    default_params: ClassVar[dict[str, Any]] = {"min_val": 0.02}

    def torch_distribution(self, theta: torch.Tensor) -> td.Distribution:
        return td.Poisson(rate=theta.exp(), validate_args=False)

    def fit_nll(self, X: torch.Tensor, theta: torch.Tensor) -> torch.Tensor:
        # drops lgamma(x + 1): ~50% of a fitting step on CPU
        return -(X * theta - theta.exp()).sum()

    def invert_g(self, X: torch.Tensor) -> torch.Tensor:
        return torch.log(X.clamp_min(self.family_params["min_val"]))


class NegativeBinomial(Poisson):
    """Negative binomial. theta = log(mean).

    Expected input: matrix with non-negative integers.
    (Note: continuous input results in pseudo-likelihood)

    family_params:
        - ``r``: fixed per-feature inverse dispersion (Risso et al.).
            Recommended: a scalar with global inv-dispersion for all cells
            (Lause et al.).
            Optional: `r` is estimated by streaming method of moments if not given.
        - ``min_val``: replaces 0 before the log;
        - ``r_min``: min expected `r` (if estimated/not provided)
        - ``r_max``: max expected `r` (if estimated/not provided)
    """

    family_name = "negative_binomial"
    default_params: ClassVar[dict[str, Any]] = {
        "min_val": 0.02,
        "r_min": 0.01,
        "r_max": 500,
    }
    nuisance_params = ("r",)

    def torch_distribution(self, theta: torch.Tensor) -> td.Distribution:
        r = self._param("r", theta)
        # torch's NB: mean = r * exp(logits)  ->  logits = theta - log r
        return td.NegativeBinomial(r, logits=theta - r.log(), validate_args=False)

    def fit_nll(self, X: torch.Tensor, theta: torch.Tensor) -> torch.Tensor:
        # drops lgamma(x + r) - lgamma(r) - lgamma(x + 1) + r log r (r is fixed)
        r = self._param("r", theta)
        return -(X * theta - (X + r) * torch.logaddexp(theta, r.log())).sum()

    def family_statistics(self, X: torch.Tensor) -> dict[str, torch.Tensor]:
        X = X.double()
        return {"s1": X.sum(0), "s2": (X * X).sum(0)}

    def initialize_family_parameters_from_statistics(
        self, stats: dict[str, torch.Tensor], n: int, mean_inv_sf: float = 1.0
    ) -> None:
        m = stats["s1"] / n
        v = (stats["s2"] - (stats["s1"] ** 2) / n) / max(n - 1, 1)
        r_max = self.family_params["r_max"]
        m_scaled = m * mean_inv_sf
        r = torch.where(
            v > m_scaled,
            m**2 / (v - m_scaled).clamp_min(1e-12),
            torch.full_like(m, r_max),
        )
        self.family_params["r"] = r.clamp(self.family_params["r_min"], r_max).float()


class Beta(ExponentialFamily):
    """Beta distribution (standard formulation, same as Mourragui et al, 2023)
    with mean parametrisation theta in (0, 1).

    Expected input: matrix with proportions (between 0 and 1). Values at and outside
    these bounds are clipped.

    family_params:
        - "nu": fixed per-feature concentration (a+b). A scalar with global value
                is accepted.
                Estimated by streaming MLE if not given.
        - "min_val" (int): min data value (replaces 0 and 1).
        - "method" (str): method use to compute the "nu" parameter per feature.
            Two possibles: "MLE" and "MM". Defaults to "MLE".
    """

    family_name = "beta"
    default_params: ClassVar[dict[str, Any]] = {"min_val": 1e-5, "method": "MLE"}
    nuisance_params = ("nu",)

    def clip_data(self, X: torch.Tensor) -> torch.Tensor:
        mv = self.family_params["min_val"]
        return X.clamp(mv, 1 - mv)

    def _mean(self, theta: torch.Tensor) -> torch.Tensor:
        # the linear projection can leave (0, 1); prefer BetaSigmoid
        return self.clip_data(theta)

    def torch_distribution(self, theta: torch.Tensor) -> td.Distribution:
        m, nu = self._mean(theta), self._param("nu", theta)
        return td.Beta(m * nu, (1 - m) * nu, validate_args=False)

    def fit_nll(self, X: torch.Tensor, theta: torch.Tensor) -> torch.Tensor:
        # drops lgamma(nu), nu log(1 - x) and the base measure (nu is fixed)
        m, nu = self._mean(theta), self._param("nu", theta)
        a, b = m * nu, (1 - m) * nu
        logit_x = torch.logit(self.clip_data(X))
        return (torch.lgamma(a) + torch.lgamma(b) - a * logit_x).sum()

    def _saturated_mean(self, X: torch.Tensor) -> torch.Tensor:
        """Solves logit(x) + psi((1-m) nu) - psi(m nu) = 0 (decreasing in m) via
        bisection in z = logit(m), followed by bracketed Newton.
        """
        lx = torch.logit(self.clip_data(X.double()))
        nu = self._param("nu", lx)
        lo, hi = torch.full_like(lx, -40.0), torch.full_like(lx, 40.0)
        for _ in range(8):
            z = (lo + hi) / 2
            pos = (
                lx
                + torch.digamma((1 - z.sigmoid()) * nu)
                - torch.digamma(z.sigmoid() * nu)
                > 0
            )
            lo, hi = torch.where(pos, z, lo), torch.where(pos, hi, z)
        z = (lo + hi) / 2
        for _ in range(8):
            m = z.sigmoid()
            a, b = m * nu, (1 - m) * nu
            g = lx + torch.digamma(b) - torch.digamma(a)
            if g.abs().max() < 1e-4:
                break
            dg = -(torch.polygamma(1, a) + torch.polygamma(1, b)) * nu * m * (1 - m)
            z = (z - g / dg).clamp(lo, hi)  # Newton step kept inside the bracket
        return z.sigmoid().to(X)

    def invert_g(self, X: torch.Tensor) -> torch.Tensor:
        return self._saturated_mean(X)

    def family_statistics(self, X: torch.Tensor) -> dict[str, torch.Tensor]:
        X = self.clip_data(X).double()
        return {
            "s1": X.sum(0),
            "s2": (X * X).sum(0),
            "slx": X.log().sum(0),
            "sl1x": torch.log1p(-X).sum(0),
        }

    def initialize_family_parameters_from_statistics(
        self, stats: dict[str, torch.Tensor], n: int, mean_inv_sf: float = 1.0
    ) -> None:
        m = stats["s1"] / n
        v = (stats["s2"] / n - m**2).clamp_min(1e-12)
        c = (m * (1 - m) / v - 1).clamp_min(1e-2)  # method of moments
        a, b = (m * c).clamp_min(1e-3), ((1 - m) * c).clamp_min(1e-3)
        if self.family_params["method"] == "MLE":  # Minka fixed point, all features
            mlx, ml1x = stats["slx"] / n, stats["sl1x"] / n
            for _ in range(200):
                s = torch.digamma(a + b)
                a_new, b_new = inverse_digamma(s + mlx), inverse_digamma(s + ml1x)
                done = max((a_new - a).abs().max(), (b_new - b).abs().max()) < 1e-8
                a, b = a_new, b_new
                if done:
                    break
        self.family_params["nu"] = (a + b).float()


class BetaSigmoid(Beta):
    """Beta with mean = sigmoid(theta): unconstrained theta.
    Note this changes the model (linear structure is sought in logit(mean)).

    Expected input: same as ``Beta``

    family_params: inherited from ``Beta``
    """

    family_name = "beta_sigmoid"

    def _mean(self, theta: torch.Tensor) -> torch.Tensor:
        return torch.sigmoid(theta)

    def invert_g(self, X: torch.Tensor) -> torch.Tensor:
        return torch.logit(self._saturated_mean(X))


class Gamma(ExponentialFamily):
    """Gamma distribution (standard formulation, same as Mourragui et al, 2023).
    shape theta + 1 and fixed per-feature rate nu.
    Saturated theta = psi^{-1}(log(nu x)) - 1.

    Expected input: matrix with non-negative, continuous variables. Values <= 0 are
    replaced by "min_val"

    family_params:
        - "min_val" (int): min data value. Defaults to 1e-5.
        - "max_val" (int): max data value. Defaults to 1e7.
        - "nu" (float): rate parameter (1/scale). Estimated using MLE.
    """

    family_name = "gamma"
    default_params: ClassVar[dict[str, Any]] = {"min_val": 1e-5, "max_val": 1e7}
    nuisance_params = ("nu",)

    def clip_data(self, X: torch.Tensor) -> torch.Tensor:
        return X.clamp(self.family_params["min_val"], self.family_params["max_val"])

    def _shape(self, theta: torch.Tensor) -> torch.Tensor:
        # the linear projection can push the shape <= 0; prefer GammaLogShape
        return theta + 1

    def torch_distribution(self, theta: torch.Tensor) -> td.Distribution:
        return td.Gamma(
            self._shape(theta), self._param("nu", theta), validate_args=False
        )

    def _saturated_shape(self, X: torch.Tensor) -> torch.Tensor:
        return inverse_digamma(torch.log(self.clip_data(X) * self._param("nu", X)))

    def invert_g(self, X: torch.Tensor) -> torch.Tensor:
        return self._saturated_shape(X) - 1.0

    def family_statistics(self, X: torch.Tensor) -> dict[str, torch.Tensor]:
        X = self.clip_data(X).double()
        return {"s1": X.sum(0), "slx": X.log().sum(0)}

    def initialize_family_parameters_from_statistics(
        self, stats: dict[str, torch.Tensor], n: int, mean_inv_sf: float = 1.0
    ) -> None:
        mean = stats["s1"] / n
        s = (torch.log(mean) - stats["slx"] / n).clamp_min(1e-10)
        a = (3 - s + torch.sqrt((s - 3) ** 2 + 24 * s)) / (12 * s)  # Minka init
        for _ in range(20):  # Newton on log a - psi(a) = s
            a = (
                a - (a.log() - torch.digamma(a) - s) / (1 / a - torch.polygamma(1, a))
            ).clamp_min(1e-6)
        self.family_params["nu"] = (a / mean).float()  # rate


class GammaLogShape(Gamma):
    """Gamma with shape = exp(theta): unconstrained theta.
    Note this changes the model (linear structure is sought in
    log(shape), i.e. log(mean) - log(nu)).

    Expected input: same as ``Gamma``

    family_params: inherited from ``Gamma``
    """

    family_name = "gamma_logshape"

    def _shape(self, theta: torch.Tensor) -> torch.Tensor:
        return theta.exp()

    def invert_g(self, X: torch.Tensor) -> torch.Tensor:
        return torch.log(self._saturated_shape(X))


class LogNormal(ExponentialFamily):
    """Log-normal with fixed per-feature sigma nu. Saturated theta = log x.

    Expected input: matrix with non-negative, continuous variables. Values <= 0 are
    replaced by "min_val"

    family_params:
        - "min_val" (int): min data value. Defaults to 1e-5.
        - "nu" (float): standard dev (sigma) of log(x). A scalar with global value
            is accepted.
    """

    family_name = "lognormal"
    default_params: ClassVar[dict[str, Any]] = {"min_val": 1e-5}
    nuisance_params = ("nu",)

    def clip_data(self, X: torch.Tensor) -> torch.Tensor:
        return X.clamp_min(self.family_params["min_val"])

    def torch_distribution(self, theta: torch.Tensor) -> td.Distribution:
        return td.LogNormal(theta, self._param("nu", theta), validate_args=False)

    def invert_g(self, X: torch.Tensor) -> torch.Tensor:
        return torch.log(self.clip_data(X))

    def family_statistics(self, X: torch.Tensor) -> dict[str, torch.Tensor]:
        lx = torch.log(self.clip_data(X)).double()
        return {"s1": lx.sum(0), "s2": (lx * lx).sum(0)}

    def initialize_family_parameters_from_statistics(
        self, stats: dict[str, torch.Tensor], n: int, mean_inv_sf: float = 1.0
    ) -> None:
        var = (stats["s2"] - stats["s1"] ** 2 / n) / max(n - 1, 1)
        self.family_params["nu"] = var.clamp_min(1e-8).sqrt().float()
