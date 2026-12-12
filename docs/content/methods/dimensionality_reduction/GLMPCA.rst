Generalized Principal Component Analysis (GLMPCA)
=================================================

Principal Component Analysis (PCA) finds the linear subspace that gives the smallest
squared reconstruction error for a given matrix. This is the maximum likelihood
solution for Gaussian data. However, single-cell data is usually not Gaussian.
For example, it can be:

- Counts (gene expression, open chromatin, histone modifications, etc.)
- Proportions (methylation ratios, allele fractions, etc.)
- Binary or categorical (mutations, presence/absence, etc.)

Generalized PCA (GLMPCA) replaces the Gaussian likelihood of PCA with the likelihood
of an exponential family distribution that fits the data.

sincei uses the saturated parameter formulation of GLMPCA
:footcite:p:`landgraf2020binary,mourragui2023percolate`. In this formulation, GLMPCA
projects the saturated parameters of the data onto a linear subspace.

Exponential family distributions
--------------------------------

Let :math:`X \in \mathbb{R}^{N \times P}` be the data matrix, with :math:`N` cells
in rows and :math:`P` features (bins, genes or other genomic regions) in columns. GLMPCA
models every entry :math:`x_{ij}` with an exponential family distribution:

.. math::

   p(x_{ij} \mid \theta_{ij}) = h(x_{ij})
   \exp\big( T(x_{ij})\,\eta(\theta_{ij}) - A(\theta_{ij}) \big)

with the parameter :math:`\theta_{ij}`, the sufficient statistic :math:`T`, the
natural parametrization :math:`\eta`, the log-partition function :math:`A` and the
base measure :math:`h`. The cost of a model :math:`\hat\Theta` is the negative
log-likelihood of the data:

.. math::

   \mathcal{L}(\hat\Theta; X) = - \sum_{i=1}^{N} \sum_{j=1}^{P}
   \log p(x_{ij} \mid \hat\theta_{ij})

For the Gaussian distribution with unit variance, :math:`\mathcal{L}` is the squared
error, and so Gaussian GLMPCA is equal to PCA.

Saturated parameters
--------------------

The saturated parameter :math:`\tilde\theta_{ij}` of an entry is the parameter that
gives the highest likelihood to that entry alone:

.. math::

   \tilde\theta_{ij} = g^{-1}(x_{ij})
   = \operatorname*{arg\,max}_{\theta} \; p(x_{ij} \mid \theta)

The saturated model :math:`\tilde\Theta = g^{-1}(X)` has one parameter for each
entry, so it fits the data perfectly. :math:`g^{-1}` is applied to every entry
separately.

The low-rank model
------------------

GLMPCA looks for a rank-:math:`K` approximation of the saturated parameters. It
centers them with a feature intercept :math:`\mu \in \mathbb{R}^P`, and projects
them onto the span of an orthonormal matrix of loadings
:math:`V \in \mathbb{R}^{P \times K}`:

.. math::

   \hat\Theta = \mathbf{1}\mu^\top + (\tilde\Theta - \mathbf{1}\mu^\top)\,V V^\top,
   \qquad V^\top V = I_K

The scores of the cells are the coordinates of this projection:

.. math::

   U = (\tilde\Theta - \mathbf{1}\mu^\top)\,V \in \mathbb{R}^{N \times K}

GLMPCA finds the :math:`V` and :math:`\mu` that minimize the cost:

.. math::

   \min_{V,\,\mu} \; \mathcal{L}\big(\mathbf{1}\mu^\top +
   (\tilde\Theta - \mathbf{1}\mu^\top)\,V V^\top;\; X\big)
   \quad \text{subject to} \quad V^\top V = I_K

The loadings :math:`V` are on the Stiefel manifold, the set of :math:`P \times K`
matrices with orthonormal columns.

Compared to other GLM-PCA methods, our formulation has these advantages:

- **Few parameters**: the model learns only :math:`V` and :math:`\mu`
  (:math:`P\,K + P` values). The number of parameters does not increase with the
  number of cells.
- **Exact out-of-sample projection**: the scores of a new cell are
  :math:`u = V^\top(g^{-1}(x) - \mu)`. This is a linear projection, and it does not
  need a new fit.
- **Stochastic optimization**: the cost is a sum over cells, and every cell depends
  only on :math:`V` and :math:`\mu`. Thus, mini-batches of cells give unbiased
  gradients, allowing GLMPCA to scale to large datasets.
- **No derivations**: a new distribution needs only its likelihood and
  :math:`g^{-1}`. Automatic differentiation computes the gradients.
- **Sparse input**: to avoid densifying the sparse matrices, we substitute the constant
  saturated parameters for all zero-elements and only use the non-zero elements for
  fitting. This keeps the computation and memory proportional to the number of non-zeros.

Truncation of the saturated parameters
--------------------------------------

For some distributions, the saturated parameter is infinite. For example, the
Poisson parameter :math:`\theta = \log \lambda` gives
:math:`\tilde\theta = \log 0 = -\infty` for a zero count. sincei clips the data
before it applies :math:`g^{-1}`, as in :footcite:t:`landgraf2020binary`. The clipping
value is a regularization parameter: a larger :math:`|\tilde\theta|` gives more
weight to the zeros.

The table shows the saturated parameter of each family, with the default clipping
values:

.. list-table::
   :header-rows: 1
   :widths: 18 32 50

   * - Family
     - Parameter :math:`\theta`
     - Saturated parameter :math:`\tilde\theta = g^{-1}(x)`
   * - ``gaussian``
     - mean, unit variance
     - :math:`x`
   * - ``poisson``
     - :math:`\log` rate
     - :math:`\log \max(x, 0.02)`
   * - ``negative_binomial``
     - :math:`\log` mean, inverse dispersion :math:`\kappa_j`
     - :math:`\log \max(x, 0.02)`
   * - ``bernoulli``
     - logit of the probability
     - :math:`\operatorname{clip}(\operatorname{logit} x, -4, 4)`
   * - ``gamma``
     - shape ç, rate :math:`\nu_j`
     - :math:`\psi^{-1}\big(\log(\nu_j x)\big) - 1`
   * - ``lognormal``
     - mean of :math:`\log x`, standard deviation :math:`\nu_j`
     - :math:`\log \max(x, 10^{-5})`
   * - ``beta``
     - mean :math:`\pi \in (0, 1)`, concentration :math:`\nu_j`
     - the root :math:`\pi` of
       :math:`\operatorname{logit} x + \psi\big((1-\pi)\nu_j\big) - \psi(\pi\nu_j) = 0`
   * - ``beta_sigmoid``
     - logit of the mean, concentration :math:`\nu_j`
     - :math:`\operatorname{logit}` of the ``beta`` root
   * - ``gamma_logshape``
     - :math:`\log` shape, rate :math:`\nu_j`
     - :math:`\log \psi^{-1}\big(\log(\nu_j x)\big)`

:math:`\psi` is the `digamma function <https://mathworld.wolfram.com/DigammaFunction.html>`_.

To avoid the projection to move :math:`\theta` out of bounds for the
``beta`` and ``gamma`` distributions, we provide the unconstrained
versions of the two (``beta_sigmoid``, and ``gamma_logshape``) which we
recommend over their cannonical version.

Nuisance parameters
~~~~~~~~~~~~~~~~~~~

Some families have one more parameter for each feature, shown with the index
:math:`j` in the table. GLMPCA can estimate it once from the column statistics of the
data, before the fit, and keep it fixed:

- ``negative_binomial``: method of moments,
  :math:`\kappa_j = \bar r_j^2 / (\sigma_j^2 - \bar x_j)` with the mean
  :math:`\bar x_j` and the variance :math:`\sigma_j^2` of the feature, clipped to
  :math:`[0.01, 500]`.
- ``beta`` and ``beta_sigmoid``: maximum likelihood with the fixed-point iteration of
  Minka, from a method of moments start.
- ``gamma`` and ``gamma_logshape``: maximum likelihood of the shape :math:`a_j` with Newton's method, and the
  rate :math:`\nu_j = a_j / \bar x_j`.
- ``lognormal``: the standard deviation of :math:`\log x`.

Note that for sparse, single-cell data the estimation of these parameters could be noisy.
Therefore, we recommend the use of a global parameter wherever possible. For example,
Lause et. al showed that a global inverse-dispersion ``r`` works well for scRNA-seq
data :footcite:t:`Lause2021Analytic`, which we recommend as default for the ``negative_binomial``
family.

Sequencing depth correction
---------------------------

We can include a size factor to correct the effects of sequencing depth per cell.
For cell :math:`i`, the size factor is :math:`s_i = L_i / \operatorname{median}(L)`,
with :math:`L_i = \sum_j x_{ij}` the total counts of the cell. It can be applied in one
of two ways:

- ``"normalize"`` fits GLMPCA on :math:`x_{ij} / s_i`. It is available for
  ``poisson``, ``negative_binomial``, ``gamma``, ``gamma_logshape`` and ``lognormal``.
- ``"offset"`` keeps the counts in the likelihood and adds :math:`\log s_i` to the
  parameters of the cell:

  .. math::

     \hat\theta_{ij} = \log s_i + \mu_j + u_i^\top v_j

  with :math:`u_i` the row of cell :math:`i` in :math:`U` and :math:`v_j` the row of
  feature :math:`j` in :math:`V`. The non-zero saturated parameters of the cell move by
  :math:`-\log s_i`, which is :math:`g^{-1}(x_{ij} / s_i)` for the log-link families. It is available for
  ``poisson``, ``negative_binomial`` and ``lognormal``.

Optimization
------------

**Initialization.** The intercept starts at the saturated parameter of the column
means, :math:`\mu_0 = g^{-1}(\bar{x})`, with :math:`\bar x_j` the mean of feature :math:`j`.
This is the maximum likelihood intercept when :math:`T(x) = x`. The loadings start with a
randomized SVD of :math:`\tilde\Theta - \mathbf{1}\mu_0^\top` on a random set of cells
(``init="spectral"``).

**Riemannian Adam (default).** The loadings :math:`V` are a parameter on the Stiefel
manifold, and the optimizer is Riemannian Adam (geoopt). Every step uses a
mini-batch of cells (see below), and a retraction keeps :math:`V` orthonormal.
The learning rate of :math:`V` is :math:`0.5 / \sqrt{P}` (default) because the entries
of an orthonormal :math:`V` are of order :math:`1/\sqrt{P}`. When the mean cost per
entry does not decrease for some epochs, the learning rate decreases by ``gamma`` (0.5
by default). The fit stops at the fourth plateau or after 100 epochs. If the cost
becomes infinite or NaN, the fit starts again with a smaller learning rate.

**L-BFGS.** With ``optimizer="lbfgs"``, GLMPCA minimizes the full cost with L-BFGS
and a strong Wolfe line search, and requires no tuning of the learning rate. It
writes :math:`V = \operatorname{qf}(Y)`, the QR retraction of a free matrix :math:`Y`.
We recommend using it for smaller dataset (up to approx. `50K` cells, or with ``fit_mode="subsample"``.

**Fit modes.** ``fit_mode`` selects the cells to use for fitting: ``"minibatch"``
(default) uses 1,024 cells by default, ``"exact"`` uses all cells in each step.
``"subsample"`` allows fitting on a random set of cells, then a projection of all cells
(using our out-of-sample projection).

Space and time complexity
-------------------------

For sparse input (anndata) with :math:`N` cells, :math:`P` features,
:math:`\mathrm{nnz}` non-zero entries, :math:`K` components, mini-batches of
:math:`b` cells:

- **Fitting time**: spectral init -> dense reconstruction + scoring = :math:`O(K,P,D)` +
  (:math:`O(b,P,D)` + :math:`O(nnz_b*d)`), where b=1024 (cells per batch). This is then
  multiplied by number of batches and `E` epochs (upto 100).

- **Transform/projection time**: :math:`O(\mathrm{nnz}\,K)`.

- **Memory**: :math:`O(nnz + P*K + c*P)` where `c` is the number of cells loaded in memory per chunk.

The chunks of a pass can run in parallel on ``n_jobs`` threads, or on a GPU, decreasing total
user time. Chunks are split up to ``n_jobs`` ways, so peak memory stays proportional to one chunk.

References
----------

.. footbibliography::
