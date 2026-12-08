// SPDX-FileCopyrightText: Copyright (c) 2026 The Lethe Authors
// SPDX-License-Identifier: Apache-2.0 WITH LLVM-exception OR LGPL-2.1-or-later

/**
 * @file qmom_source_terms.h
 * @brief Mechanisms that evolve the particle size distribution of the QMOM
 * physics in phase space: growth, nucleation and coalescence.
 *
 * Each mechanism is a family of models: an abstract base class, one derived
 * class per model of the parameter file and a factory, model_cast(), that
 * builds the model selected in the parameters. The models only use standard
 * vectors and do not depend on QMOMKit. QMOMSourceTerms gathers the models of
 * the three mechanisms and wraps them into the callbacks of QMOMKit.
 *
 * The phase space has a single dimension, the internal coordinate \f$\xi\f$ of
 * the particles. The phase-space quadrature of the distribution is a set of
 * nodes, each with a weight (number of particles per m^3) and an abscissa
 * (value of \f$\xi\f$). The growth and nucleation models apply to any internal
 * coordinate; the coalescence model, which conserves the volume of the
 * particles, requires \f$\xi\f$ to be the particle size, in m. The units below
 * are given for that case.
 *
 * Local scalars: the phase-space evolution is done independently at every
 * degree of freedom, and every model receives the values of the QMOM scalars
 * at the degree of freedom being evolved, the "local scalars". They are
 * ordered as the scalars of the QMOM subsection. They are constant during the
 * phase-space step: they are the values at the end of the transport in
 * physical space. The generic models do not use them, while the models of the
 * lipid nanoparticle production compute the local supersaturation of the
 * lipid from them.
 */

#ifndef lethe_qmom_source_terms_h
#define lethe_qmom_source_terms_h

#include <core/parameters_multiphysics.h>

#include <deal.II/base/function_parser.h>

#ifdef LETHE_WITH_QMOMKIT
#  include <qmomkit/moment_source.hpp>
#  include <qmomkit/node_advection.hpp>
#endif

#include <memory>
#include <string>
#include <vector>

using namespace dealii;

/**
 * @brief Base class of the growth models.
 *
 * The growth rate \f$G\f$ is the velocity of the particle size \f$\xi\f$ in
 * phase space, in m/s: the abscissa of every node of the phase-space quadrature
 * moves with \f$d\xi/dt = G\f$, while its weight is unchanged.
 */
class QMOMGrowthModelBase
{
public:
  virtual ~QMOMGrowthModelBase() = default;

  /**
   * @brief Build the growth model selected in the "growth" subsection.
   *
   * @param[in] growth_parameters Parameters of the "growth" subsection.
   *
   * @return Growth model.
   */
  static std::unique_ptr<QMOMGrowthModelBase>
  model_cast(const Parameters::QMOMGrowth &growth_parameters);

  /**
   * @brief Compute the growth rate of every node of the phase-space
   * quadrature.
   *
   * @param[in] time Time, in s.
   * @param[in] local_scalars Values of the scalars at the degree of freedom
   * (see the file description).
   * @param[in] abscissas Sizes of the nodes, in m.
   * @param[out] growth_rates Growth rates of the nodes, in m/s, of the size of
   * abscissas.
   */
  virtual void
  compute_growth_rates(const double               time,
                       const std::vector<double> &local_scalars,
                       const std::vector<double> &abscissas,
                       std::vector<double>       &growth_rates) const = 0;
};

/**
 * @brief Constant growth: \f$G = a\f$. All the sizes increase by the same
 * amount.
 */
class QMOMConstantGrowth : public QMOMGrowthModelBase
{
public:
  /**
   * @brief Constructor.
   *
   * @param[in] growth_coefficient Growth rate \f$a\f$, in m/s.
   */
  explicit QMOMConstantGrowth(const double growth_coefficient);

  /**
   * @brief Compute the growth rate of every node: \f$G = a\f$.
   *
   * @param[in] time Time, in s (unused).
   * @param[in] local_scalars Values of the scalars at the degree of freedom
   * (unused).
   * @param[in] abscissas Sizes of the nodes, in m.
   * @param[out] growth_rates Growth rates of the nodes, in m/s.
   */
  void
  compute_growth_rates(const double               time,
                       const std::vector<double> &local_scalars,
                       const std::vector<double> &abscissas,
                       std::vector<double>       &growth_rates) const override;

private:
  /// Growth rate \f$a\f$ [m/s]
  const double growth_coefficient;
};

/**
 * @brief Linear growth: \f$G = a \xi\f$. All the sizes are multiplied by
 * \f$e^{a t}\f$.
 */
class QMOMLinearGrowth : public QMOMGrowthModelBase
{
public:
  /**
   * @brief Constructor.
   *
   * @param[in] growth_coefficient Coefficient \f$a\f$, in 1/s.
   */
  explicit QMOMLinearGrowth(const double growth_coefficient);

  /**
   * @brief Compute the growth rate of every node: \f$G = a \xi\f$.
   *
   * @param[in] time Time, in s (unused).
   * @param[in] local_scalars Values of the scalars at the degree of freedom
   * (unused).
   * @param[in] abscissas Sizes of the nodes, in m.
   * @param[out] growth_rates Growth rates of the nodes, in m/s.
   */
  void
  compute_growth_rates(const double               time,
                       const std::vector<double> &local_scalars,
                       const std::vector<double> &abscissas,
                       std::vector<double>       &growth_rates) const override;

private:
  /// Coefficient \f$a\f$ [1/s]
  const double growth_coefficient;
};

/**
 * @brief Growth rate given by an expression of the particle size \f$\xi\f$
 * and of the time \f$t\f$.
 *
 * The expression is evaluated by a parser for every node, which is slower than
 * the other models.
 */
class QMOMFunctionGrowth : public QMOMGrowthModelBase
{
public:
  /**
   * @brief Constructor. Parses the expression.
   *
   * @param[in] function_expression Expression of the growth rate, in m/s, in
   * terms of xi, in m, and t, in s.
   */
  explicit QMOMFunctionGrowth(const std::string &function_expression);

  /**
   * @brief Compute the growth rate of every node by evaluating the expression
   * at its size.
   *
   * @param[in] time Time, in s.
   * @param[in] local_scalars Values of the scalars at the degree of freedom
   * (unused).
   * @param[in] abscissas Sizes of the nodes, in m.
   * @param[out] growth_rates Growth rates of the nodes, in m/s.
   */
  void
  compute_growth_rates(const double               time,
                       const std::vector<double> &local_scalars,
                       const std::vector<double> &abscissas,
                       std::vector<double>       &growth_rates) const override;

private:
  /// Growth rate as a function of xi (the "spatial" variable) and t. It is
  /// mutable, since its time is set at every evaluation.
  mutable FunctionParser<1> growth_function;
};

/**
 * @brief Base class of the nucleation models.
 *
 * The nucleation creates particles at the rate \f$J\f$, in 1/(m^3 s), whose
 * sizes follow a log-normal distribution: the rate of change of the moment
 * \f$M_k\f$ is \f$J\f$ times the moment \f$k\f$ of the distribution of the
 * nuclei. It does not depend on
 * the particles that already exist, so it also creates particles where there
 * are none.
 */
class QMOMNucleationModelBase
{
public:
  virtual ~QMOMNucleationModelBase() = default;

  /**
   * @brief Build the nucleation model selected in the "nucleation"
   * subsection.
   *
   * @param[in] nucleation_parameters Parameters of the "nucleation"
   * subsection.
   *
   * @return Nucleation model.
   */
  static std::unique_ptr<QMOMNucleationModelBase>
  model_cast(const Parameters::QMOMNucleation &nucleation_parameters);

  /**
   * @brief Compute the rate of change of the moments due to the nucleation.
   *
   * @param[in] time Time, in s.
   * @param[in] local_scalars Values of the scalars at the degree of freedom
   * (see the file description).
   * @param[out] moment_rates Rates of change \f$dM_k/dt\f$ of the moments, of
   * the size of the number of moments.
   */
  virtual void
  compute_moment_rates(const double               time,
                       const std::vector<double> &local_scalars,
                       std::vector<double>       &moment_rates) const = 0;
};

/**
 * @brief Log-normal distribution of the sizes of the nuclei, given by its mean
 * size and standard deviation.
 *
 * Its moments are
 * \f[
 * E[\xi^k] = \exp\left(k \mu + \frac{k^2 s^2}{2}\right),
 * \f]
 * with \f$s^2 = \ln(1 + \sigma^2 / m^2)\f$ and \f$\mu = \ln m - s^2 / 2\f$,
 * where \f$m\f$ is the mean size and \f$\sigma\f$ the standard deviation.
 */
class QMOMLogNormalNuclei
{
public:
  /**
   * @brief Constructor.
   *
   * @param[in] mean_size Mean size \f$m\f$ of the nuclei, in m.
   * @param[in] standard_deviation Standard deviation \f$\sigma\f$ of the size
   * of the nuclei, in m.
   */
  QMOMLogNormalNuclei(const double mean_size, const double standard_deviation);

  /**
   * @brief Fill the rates of change of the moments due to a nucleation at the
   * rate \f$J\f$: \f$dM_k/dt = J E[\xi^k]\f$.
   *
   * @param[in] nucleation_rate Nucleation rate \f$J\f$, in 1/(m^3 s).
   * @param[out] moment_rates Rates of change \f$dM_k/dt\f$ of the moments.
   */
  void
  fill_moment_rates(const double         nucleation_rate,
                    std::vector<double> &moment_rates) const;

private:
  /// Mean \f$\mu\f$ of the logarithm of the size
  const double log_mean;

  /// Variance \f$s^2\f$ of the logarithm of the size
  const double log_variance;
};

/**
 * @brief Constant nucleation rate \f$J = a\f$: \f$dM_k/dt = a E[\xi^k]\f$,
 * with \f$E[\xi^k]\f$ the moments of the log-normal distribution of the
 * nuclei.
 */
class QMOMConstantNucleation : public QMOMNucleationModelBase
{
public:
  /**
   * @brief Constructor.
   *
   * @param[in] nucleation_coefficient Nucleation rate \f$a\f$, in 1/(m^3 s).
   * @param[in] nuclei_mean_size Mean size of the nuclei, in m.
   * @param[in] nuclei_standard_deviation Standard deviation of the size of the
   * nuclei, in m.
   */
  QMOMConstantNucleation(const double nucleation_coefficient,
                         const double nuclei_mean_size,
                         const double nuclei_standard_deviation);

  /**
   * @brief Compute the rate of change of the moments:
   * \f$dM_k/dt = a E[\xi^k]\f$.
   *
   * @param[in] time Time, in s (unused).
   * @param[in] local_scalars Values of the scalars at the degree of freedom
   * (unused).
   * @param[out] moment_rates Rates of change \f$dM_k/dt\f$ of the moments.
   */
  void
  compute_moment_rates(const double               time,
                       const std::vector<double> &local_scalars,
                       std::vector<double>       &moment_rates) const override;

private:
  /// Nucleation rate \f$a\f$ [1/(m^3 s)]
  const double nucleation_coefficient;

  /// Size distribution of the nuclei
  const QMOMLogNormalNuclei nuclei;
};

/**
 * @brief Nucleation rate \f$J\f$ given by an expression of the time \f$t\f$.
 *
 * The moments change at the rate \f$dM_k/dt = J(t) E[\xi^k]\f$, with
 * \f$E[\xi^k]\f$ the moments of the log-normal distribution of the nuclei.
 */
class QMOMFunctionNucleation : public QMOMNucleationModelBase
{
public:
  /**
   * @brief Constructor. Parses the expression.
   *
   * @param[in] function_expression Expression of the nucleation rate, in
   * 1/(m^3 s), in terms of t, in s.
   * @param[in] nuclei_mean_size Mean size of the nuclei, in m.
   * @param[in] nuclei_standard_deviation Standard deviation of the size of the
   * nuclei, in m.
   */
  QMOMFunctionNucleation(const std::string &function_expression,
                         const double       nuclei_mean_size,
                         const double       nuclei_standard_deviation);

  /**
   * @brief Compute the rate of change of the moments:
   * \f$dM_k/dt = J(t) E[\xi^k]\f$.
   *
   * @param[in] time Time, in s.
   * @param[in] local_scalars Values of the scalars at the degree of freedom
   * (unused).
   * @param[out] moment_rates Rates of change \f$dM_k/dt\f$ of the moments.
   */
  void
  compute_moment_rates(const double               time,
                       const std::vector<double> &local_scalars,
                       std::vector<double>       &moment_rates) const override;

private:
  /// Nucleation rate as a function of t. The time is its only variable, so it
  /// takes the place of the spatial coordinate of the parser.
  FunctionParser<1> nucleation_function;

  /// Size distribution of the nuclei
  const QMOMLogNormalNuclei nuclei;
};

/**
 * @brief Base class of the coalescence models.
 *
 * Two particles of sizes \f$\xi_1\f$ and \f$\xi_2\f$ merge at the rate given by
 * the kernel \f$\beta(\xi_1, \xi_2)\f$, in m^3/s, into a particle of the same
 * total volume, of size \f$(\xi_1^3 + \xi_2^3)^{1/3}\f$. With a phase-space
 * quadrature of weights \f$w_i\f$ and abscissas \f$\xi_i\f$, the rate of change
 * of the moment \f$M_k\f$ is:
 * \f[
 * \frac{dM_k}{dt} = \frac{1}{2} \sum_i \sum_j w_i w_j \beta(\xi_i, \xi_j)
 * \left[(\xi_i^3 + \xi_j^3)^{k/3} - \xi_i^k - \xi_j^k\right],
 * \f]
 * so that \f$M_3\f$, proportional to the volume of the particles, is
 * conserved. The
 * derived classes only provide the kernel.
 */
class QMOMCoalescenceModelBase
{
public:
  virtual ~QMOMCoalescenceModelBase() = default;

  /**
   * @brief Build the coalescence model selected in the "coalescence"
   * subsection.
   *
   * @param[in] coalescence_parameters Parameters of the "coalescence"
   * subsection.
   *
   * @return Coalescence model.
   */
  static std::unique_ptr<QMOMCoalescenceModelBase>
  model_cast(const Parameters::QMOMCoalescence &coalescence_parameters);

  /**
   * @brief Compute the coalescence kernel of two particles.
   *
   * @param[in] time Time, in s.
   * @param[in] local_scalars Values of the scalars at the degree of freedom
   * (see the file description).
   * @param[in] first_size Size \f$\xi_1\f$ of the first particle, in m.
   * @param[in] second_size Size \f$\xi_2\f$ of the second particle, in m.
   *
   * @return Kernel \f$\beta(\xi_1, \xi_2)\f$, in m^3/s.
   */
  virtual double
  compute_kernel(const double               time,
                 const std::vector<double> &local_scalars,
                 const double               first_size,
                 const double               second_size) const = 0;

  /**
   * @brief Compute the rate of change of the moments due to the coalescence
   * of the nodes of a phase-space quadrature (see the class description).
   *
   * The pairs that include a node of non-positive size are skipped, since these
   * nodes hold no particle that can merge.
   *
   * @param[in] time Time, in s.
   * @param[in] local_scalars Values of the scalars at the degree of freedom
   * (see the file description).
   * @param[in] weights Weights of the nodes, in 1/m^3.
   * @param[in] abscissas Sizes of the nodes, in m.
   * @param[out] moment_rates Rates of change \f$dM_k/dt\f$ of the moments, of
   * the size of the number of moments.
   */
  void
  compute_moment_rates(const double               time,
                       const std::vector<double> &local_scalars,
                       const std::vector<double> &weights,
                       const std::vector<double> &abscissas,
                       std::vector<double>       &moment_rates) const;
};

/**
 * @brief Constant coalescence kernel: \f$\beta = a\f$. Then
 * \f$dM_0/dt = -a M_0^2 / 2\f$.
 */
class QMOMConstantCoalescence : public QMOMCoalescenceModelBase
{
public:
  /**
   * @brief Constructor.
   *
   * @param[in] coalescence_coefficient Kernel \f$a\f$, in m^3/s.
   */
  explicit QMOMConstantCoalescence(const double coalescence_coefficient);

  /**
   * @brief Compute the coalescence kernel: \f$\beta = a\f$.
   *
   * @param[in] time Time, in s (unused).
   * @param[in] local_scalars Values of the scalars at the degree of freedom
   * (unused).
   * @param[in] first_size Size of the first particle, in m (unused).
   * @param[in] second_size Size of the second particle, in m (unused).
   *
   * @return Kernel \f$a\f$, in m^3/s.
   */
  double
  compute_kernel(const double               time,
                 const std::vector<double> &local_scalars,
                 const double               first_size,
                 const double               second_size) const override;

private:
  /// Kernel \f$a\f$ [m^3/s]
  const double coalescence_coefficient;
};

/**
 * @brief Coalescence kernel given by an expression of the sizes \f$\xi_1\f$
 * and \f$\xi_2\f$ of the two particles and of the time \f$t\f$.
 *
 * The expression is evaluated by a parser for every pair of nodes, which is
 * slower than the constant model.
 */
class QMOMFunctionCoalescence : public QMOMCoalescenceModelBase
{
public:
  /**
   * @brief Constructor. Parses the expression.
   *
   * @param[in] function_expression Expression of the kernel, in m^3/s, in
   * terms of xi_1 and xi_2, in m, and t, in s.
   */
  explicit QMOMFunctionCoalescence(const std::string &function_expression);

  /**
   * @brief Compute the coalescence kernel by evaluating the expression.
   *
   * @param[in] time Time, in s.
   * @param[in] local_scalars Values of the scalars at the degree of freedom
   * (unused).
   * @param[in] first_size Size \f$\xi_1\f$ of the first particle, in m.
   * @param[in] second_size Size \f$\xi_2\f$ of the second particle, in m.
   *
   * @return Kernel \f$\beta(\xi_1, \xi_2)\f$, in m^3/s.
   */
  double
  compute_kernel(const double               time,
                 const std::vector<double> &local_scalars,
                 const double               first_size,
                 const double               second_size) const override;

private:
  /// Kernel as a function of xi_1 and xi_2 (the "spatial" variables) and t.
  /// It is mutable, since its time is set at every evaluation.
  mutable FunctionParser<2> coalescence_function;
};

/**
 * @brief Local state of the mixture of the lipid nanoparticle (LNP)
 * production at a degree of freedom, computed from its local scalars.
 */
struct QMOMLipidNanoparticleLocalState
{
  /// Volume fraction of the aqueous phase in the mixture [-]
  double aqueous_volume_fraction;

  /// Solubility of the lipid in the mixture, \f$C_\infty\f$ [kg/m^3]
  double solubility;

  /// Supersaturation of the lipid, \f$S = C / C_\infty\f$ [-]
  double supersaturation;
};

/**
 * @brief Properties of the mixture of the lipid nanoparticle (LNP) production
 * shared by its nucleation, growth and coalescence models.
 *
 * The models follow Shin et al., Chem. Eng. J. 523 (2025).
 *
 * The local scalars of the process are the ethanol concentration \f$c_e\f$
 * and the free lipid concentration \f$C\f$, both in kg/m^3, ordered as the
 * enumerators of Parameters::QMOMLipidNanoparticleScalar. The organic (ethanol)
 * volume fraction is \f$\phi_o = c_e / \rho_o\f$, clipped to [0, 1], and the
 * aqueous volume fraction is \f$\phi_a = 1 - \phi_o\f$. The mole fraction
 * solubility of the lipid in the mixture interpolates the logarithms of the
 * solubilities in the pure phases,
 * \f$\ln x = \phi_a \ln x_a + \phi_o \ln x_o\f$, and the solubility is:
 * \f[
 * C_\infty = \frac{M_l x}{1 - x}
 * \left(\frac{\phi_a \rho_a}{M_a} + \frac{\phi_o \rho_o}{M_o}\right).
 * \f]
 * The supersaturation is \f$S = C / C_\infty\f$, with \f$C\f$ clipped to
 * non-negative values.
 */
class QMOMLipidNanoparticleMixture
{
public:
  /**
   * @brief Constructor.
   *
   * @param[in] process_parameters Parameters of the "lipid nanoparticle
   * production" subsection.
   * @param[in] physical_constants Parameters of the "physical constants"
   * subsection.
   */
  QMOMLipidNanoparticleMixture(
    const Parameters::QMOMLipidNanoparticleProduction &process_parameters,
    const Parameters::QMOMPhysicalConstants           &physical_constants);

  /**
   * @brief Compute the composition, the solubility and the supersaturation of
   * the mixture from the local scalars (see the class description).
   *
   * @param[in] local_scalars Ethanol and free lipid concentrations, in kg/m^3.
   *
   * @return Local state of the mixture.
   */
  QMOMLipidNanoparticleLocalState
  compute_local_state(const std::vector<double> &local_scalars) const;

  /**
   * @brief Compute the equilibrium supersaturation of a particle.
   *
   * The equilibrium supersaturation is defined by
   * \f$S^* = \exp(\alpha_\text{cap} / \xi)\f$, and represents the
   * supersaturation below which it dissolves (Gibbs-Thomson), with
   * \f$\alpha_\text{cap}\f$ the capillary length.
   *
   * @param[in] size Size \f$\xi\f$ of the particle, in m (positive).
   *
   * @return Equilibrium supersaturation \f$S^*\f$.
   */
  double
  compute_equilibrium_supersaturation(const double size) const;

  /**
   * @brief Compute the critical size of the nuclei,
   * \f$L_c = \alpha_\text{cap} / \ln S\f$.
   *
   * @param[in] supersaturation Supersaturation \f$S\f$, greater than 1.
   *
   * @return Critical size \f$L_c\f$, in m.
   */
  double
  compute_critical_size(const double supersaturation) const;

  /**
   * @brief Compute the inverse of the Debye length of the local mixture.
   *
   * \f[
   * \kappa = \sqrt{\frac{2 e^2 N_A c_i}{\varepsilon_0 \varepsilon_r k_B T}},
   * \f]
   * with \f$c_i\f$ the ion concentration of the mixture and
   * \f$\varepsilon_r = \phi_a \varepsilon_a + \phi_o \varepsilon_o\f$ the
   * relative permittivity of the local mixture.
   *
   * @param[in] aqueous_volume_fraction Aqueous volume fraction \f$\phi_a\f$.
   *
   * @return Inverse Debye length \f$\kappa\f$, in 1/m.
   */
  double
  compute_inverse_debye_length(const double aqueous_volume_fraction) const;

  /**
   * @brief Compute the part of the electrostatic repulsion energy that does
   * not depend on the particles.
   *
   * This prefactor is
   * \f[
   * \frac{128 \pi N_A c_i k_B T}{\kappa^2}
   * \tanh^2\left(\frac{e \psi}{4 k_B T}\right)
   * = 64 \pi \varepsilon_0 \varepsilon_r \left(\frac{k_B T}{e}\right)^2
   * \tanh^2\left(\frac{e \psi}{4 k_B T}\right),
   * \f]
   * since \f$\kappa^2\f$ is proportional to the ion concentration \f$c_i\f$.
   * The second form is used, so that the prefactor stays finite without ions.
   *
   * @param[in] aqueous_volume_fraction Aqueous volume fraction \f$\phi_a\f$.
   *
   * @return Electrostatic prefactor, in J/m.
   */
  double
  compute_electrostatic_prefactor(const double aqueous_volume_fraction) const;

  /// Parameters of the process
  const Parameters::QMOMLipidNanoparticleProduction parameters;

  /// Physical constants
  const Parameters::QMOMPhysicalConstants constants;

  /// Thermal energy \f$k_B T\f$ [J]
  const double thermal_energy;

  /// Capillary length \f$\alpha_\text{cap} = 4 \sigma v_m / (k_B T)\f$ [m]
  const double capillary_length;
};

/**
 * @brief Growth of the lipid nanoparticles, without dissolution.
 *
 * The integration of the lipids at the surface of a particle of size \f$\xi\f$
 * gives the growth rate \f$k_g \xi (C_s - C_\text{eq})\f$, with \f$k_g\f$ the
 * growth factor, \f$C_s\f$ the free lipid concentration at the surface and
 * \f$C_\text{eq} = C_\infty S^*(\xi)\f$ the equilibrium concentration of the
 * particle. When the diffusion of the free lipids limits the growth as well,
 * the quasi-steady diffusion to a sphere gives
 * \f$4 D (C - C_s) / (\rho_l \xi)\f$, with \f$D\f$ the lipid diffusivity
 * and \f$\rho_l\f$ the lipid density. Eliminating \f$C_s\f$:
 * \f[
 * G = \max\left(\frac{k_g \xi C_\infty (S - S^*(\xi))}
 *                      {1 + k_g \rho_l \xi^2 / (4 D)}, 0\right),
 * \f]
 * where the denominator is 1 when only the surface integration limits the
 * growth. Particles smaller than their equilibrium size do not grow, but do
 * not dissolve either.
 */
class QMOMLipidNanoparticleGrowth : public QMOMGrowthModelBase
{
public:
  /**
   * @brief Constructor.
   *
   * @param[in] mixture Properties of the mixture.
   */
  explicit QMOMLipidNanoparticleGrowth(
    const QMOMLipidNanoparticleMixture &mixture);

  /**
   * @brief Compute the growth rate of every node.
   *
   * @param[in] time Time, in s (unused).
   * @param[in] local_scalars Ethanol and free lipid concentrations, in kg/m^3.
   * @param[in] abscissas Sizes of the nodes, in m.
   * @param[out] growth_rates Growth rates of the nodes, in m/s.
   */
  void
  compute_growth_rates(const double               time,
                       const std::vector<double> &local_scalars,
                       const std::vector<double> &abscissas,
                       std::vector<double>       &growth_rates) const override;

private:
  /// Properties of the mixture
  const QMOMLipidNanoparticleMixture mixture;

  /// Coefficient \f$k_g \rho_l / (4 D)\f$ of the diffusion term of the
  /// denominator of the growth rate, zero when only the surface integration
  /// limits the growth [1/m^2]
  const double diffusion_limitation_coefficient;
};

/**
 * @brief Classical nucleation of the lipid nanoparticles.
 *
 * In a supersaturated mixture (\f$S > 1\f$), the nucleation rate is
 * \f[
 * J = A \exp\left(-\frac{16 \pi \sigma^3 v_m^2}{3 (k_B T)^3 (\ln S)^2}\right),
 * \f]
 * with \f$A\f$ the nucleation factor, \f$\sigma\f$ the surface tension and
 * \f$v_m\f$ the molecular volume of the lipid. The sizes of the nuclei follow
 * a log-normal distribution whose mean is the critical size \f$L_c\f$ and
 * whose standard deviation is the nuclei standard deviation. There is no
 * nucleation for \f$S \le 1\f$.
 */
class QMOMLipidNanoparticleNucleation : public QMOMNucleationModelBase
{
public:
  /**
   * @brief Constructor.
   *
   * @param[in] mixture Properties of the mixture.
   */
  explicit QMOMLipidNanoparticleNucleation(
    const QMOMLipidNanoparticleMixture &mixture);

  /**
   * @brief Compute the nucleation rate \f$J\f$ (see the class description).
   *
   * @param[in] supersaturation Supersaturation \f$S\f$.
   *
   * @return Nucleation rate \f$J\f$, in 1/(m^3 s), zero if \f$S \le 1\f$.
   */
  double
  compute_nucleation_rate(const double supersaturation) const;

  /**
   * @brief Compute the rate of change of the moments.
   *
   * The rates are \f$J E[\xi^k]\f$, with \f$E[\xi^k]\f$ the moments of the
   * distribution of the nuclei.
   *
   * @param[in] time Time, in s (unused).
   * @param[in] local_scalars Ethanol and free lipid concentrations, in kg/m^3.
   * @param[out] moment_rates Rates of change \f$dM_k/dt\f$ of the moments.
   */
  void
  compute_moment_rates(const double               time,
                       const std::vector<double> &local_scalars,
                       std::vector<double>       &moment_rates) const override;

private:
  /// Properties of the mixture
  const QMOMLipidNanoparticleMixture mixture;

  /// Coefficient of the exponent of the nucleation rate,
  /// \f$c = 16 \pi \sigma^3 v_m^2 / (3 (k_B T)^3)\f$, so that
  /// \f$J = A \exp(-c / (\ln S)^2)\f$
  const double exponent_coefficient;
};

/**
 * @brief Coalescence of the lipid nanoparticles.
 *
 * The kernel is the Brownian (Smoluchowski) kernel times the attachment
 * efficiency of the Fuchs model,
 * \f[
 * \beta = \frac{2 k_B T (\xi_1 + \xi_2)^2}{3 \mu \xi_1 \xi_2} \alpha,
 * \f]
 * with \f$\mu\f$ the viscosity of the mixture and
 * \f$\alpha = \min(k_\text{PEG} / W, k_\text{PEG})\f$, with
 * \f$k_\text{PEG}\f$ the PEG factor and \f$W\f$ the stability ratio:
 * \f[
 * W = r_s \int_0^\infty \frac{\exp(\Phi(a) / (k_B T))}{(a + r_s)^2} da,
 * \f]
 * where \f$a\f$ is the distance between the surfaces of the particles,
 * \f$r_s\f$ the sum of their radii and \f$\Phi\f$ the sum of the van der
 * Waals attraction and of the electrostatic repulsion. The integral is
 * computed in \f$u = \ln a\f$ between min_separation and max_separation, with
 * the composite Simpson 1/3 rule on n_intervals of width \f$h\f$:
 * \f[
 * \int g(u) \, du \approx \frac{h}{3} \left(g_0 + 4 g_1 + 2 g_2 + \dots +
 * 4 g_{n-1} + g_n\right),
 * \f]
 * plus the analytical tail \f$1 / (a + r_s)\f$ evaluated at max_separation,
 * beyond which the interaction vanishes.
 */
class QMOMLipidNanoparticleCoalescence : public QMOMCoalescenceModelBase
{
public:
  /**
   * @brief Constructor.
   *
   * Computes once the points and weights of the composite Simpson rule of the
   * stability ratio (see the class description): the distances between the
   * particle surfaces, spaced logarithmically between min_separation and
   * max_separation, and the weights in \f$\ln a\f$.
   *
   * @param[in] mixture Properties of the mixture.
   */
  explicit QMOMLipidNanoparticleCoalescence(
    const QMOMLipidNanoparticleMixture &mixture);

  /**
   * @brief Compute the stability ratio \f$W\f$ of two particles (see the
   * class description).
   *
   * @param[in] first_size Size of the first particle, in m (positive).
   * @param[in] second_size Size of the second particle, in m (positive).
   * @param[in] aqueous_volume_fraction Aqueous volume fraction \f$\phi_a\f$.
   *
   * @return Stability ratio \f$W\f$.
   */
  double
  compute_stability_ratio(const double first_size,
                          const double second_size,
                          const double aqueous_volume_fraction) const;

  /**
   * @brief Compute the coalescence kernel.
   *
   * @param[in] time Time, in s (unused).
   * @param[in] local_scalars Ethanol and free lipid concentrations, in kg/m^3.
   * @param[in] first_size Size \f$\xi_1\f$ of the first particle, in m
   * (positive).
   * @param[in] second_size Size \f$\xi_2\f$ of the second particle, in m
   * (positive).
   *
   * @return Kernel \f$\beta(\xi_1, \xi_2)\f$, in m^3/s.
   */
  double
  compute_kernel(const double               time,
                 const std::vector<double> &local_scalars,
                 const double               first_size,
                 const double               second_size) const override;

private:
  /// Smallest distance between the particle surfaces of the integral [m]
  static constexpr double min_separation = 1e-13;

  /// Largest distance between the particle surfaces of the integral [m],
  /// beyond which the interaction energy is negligible
  static constexpr double max_separation = 1e-5;

  /// Number of intervals of the Simpson rule (even). 400 intervals give a
  /// stability ratio within 1e-9 of a 20000-interval reference for sizes
  /// between 0.3 and 300 nm.
  static constexpr unsigned int n_intervals = 400;

  /// Properties of the mixture
  const QMOMLipidNanoparticleMixture mixture;

  /// Distances between the particle surfaces at the points of the composite
  /// Simpson rule [m]
  std::vector<double> separations;

  /// Weights of the composite Simpson rule in ln a, one per separation [-]
  std::vector<double> separation_weights;
};

/**
 * @brief Phase-space mechanisms of the QMOM physics.
 *
 * They are built from the parameters of the "QMOM" subsection: the models of
 * the enabled mechanisms, wrapped into the callbacks of QMOMKit.
 *
 * The models depend on the process. With the generic process, they are given
 * by the "growth", "nucleation" and "coalescence" subsections. With the
 * lipid_nanoparticle_production process, they are the models of the process,
 * whose parameters are in the "lipid nanoparticle production" subsection, and
 * the particles consume the free lipids (see update_local_scalars()).
 *
 * The callbacks are built once, at construction, and read the local scalars
 * stored in this object: set_local_scalars() must be called at every degree of
 * freedom, before its moments are evolved. Since the callbacks refer to this
 * object, it can be neither copied nor moved.
 */
class QMOMSourceTerms
{
public:
  /**
   * @brief Constructor. Builds the model of every enabled mechanism and the
   * callbacks of QMOMKit.
   *
   * @param[in] qmom_parameters Parameters of the "QMOM" subsection.
   */
  explicit QMOMSourceTerms(const Parameters::QMOM &qmom_parameters);

  QMOMSourceTerms(const QMOMSourceTerms &) = delete;
  QMOMSourceTerms &
  operator=(const QMOMSourceTerms &) = delete;

  /**
   * @brief Indicate whether the nucleation is enabled.
   *
   * @return True if the nucleation is enabled.
   */
  bool
  nucleation_is_enabled() const
  {
    return nucleation_model != nullptr;
  }

  /**
   * @brief Set the values of the scalars at the degree of freedom whose
   * moments are evolved next (see the file description).
   *
   * @param[in] new_local_scalars Values of the scalars, ordered as the scalars
   * of the QMOM subsection.
   */
  void
  set_local_scalars(const std::vector<double> &new_local_scalars);

  /**
   * @brief Indicate whether the phase-space evolution changes the scalars.
   *
   * If it does, update_local_scalars() must be called.
   *
   * @return True if the particles exchange mass with the scalars.
   */
  bool
  scalars_are_coupled() const
  {
    return lipid_mixture != nullptr;
  }

  /**
   * @brief Indicate whether the mechanisms compute their rates from clipped
   * values of the local scalars.
   *
   * @return True if the current local scalars are clipped.
   */
  bool
  local_scalars_are_clipped() const;

  /**
   * @brief Update the scalars of a degree of freedom with the change of its
   * moments over the phase-space step.
   *
   * Only the processes whose particles exchange mass with the scalars (see
   * scalars_are_coupled()) change them; the scalars of the other processes,
   * such as the generic process, are left unchanged. Since the mechanisms use
   * the scalars at the start of the phase-space step, a large time step can
   * drive a scalar to a negative value: a negative value within round-off is
   * set to zero, while a larger one is recorded (see
   * local_scalars_are_negative()).
   *
   * With `set process = lipid nanoparticle production`, the mass of lipid
   * gained by the particles is taken from the free lipids:
   * \f$C \leftarrow C - \rho_l k_v (M_3 - M_3^0)\f$, with \f$\rho_l\f$ the
   * density of the lipid and \f$k_v\f$ the volume shape factor. The other
   * scalars are unchanged.
   *
   * @param[in] moments_before Moments before the phase-space step.
   * @param[in] moments_after Moments after the phase-space step.
   * @param[in,out] scalars Scalars of the degree of freedom, before the
   * phase-space step on input and after it on output.
   */
  void
  update_local_scalars(const std::vector<double> &moments_before,
                       const std::vector<double> &moments_after,
                       std::vector<double>       &scalars);

  /**
   * @brief Indicate whether the last call of update_local_scalars() drove a
   * scalar to a negative value beyond round-off, i.e. whether the particles
   * consumed more of a scalar than available.
   *
   * @return True if a scalar became negative beyond round-off.
   */
  bool
  local_scalars_are_negative() const
  {
    return has_negative_local_scalars;
  }

  /**
   * @brief Compute the rate of change of the moments due to the nucleation
   * alone, which is zero if the nucleation is disabled.
   *
   * It is used where there are no particles, so that there is no phase-space
   * quadrature to grow or coalesce.
   *
   * @param[in] time Time, in s.
   * @param[out] moment_rates Rates of change \f$dM_k/dt\f$ of the moments, of
   * the size of the number of moments.
   */
  void
  compute_nucleation_moment_rates(const double         time,
                                  std::vector<double> &moment_rates) const;

#ifdef LETHE_WITH_QMOMKIT
  /**
   * @brief Get the velocity of the nodes of the phase-space quadrature: the
   * growth rate, or zero if the growth is disabled.
   *
   * @return Reference to the phase-space velocity.
   */
  const qmomkit::PhaseSpaceVelocity &
  get_phase_space_velocity() const
  {
    return phase_space_velocity;
  }

  /**
   * @brief Get the moment source: the coalescence, or zero if it is disabled.
   *
   * @return Reference to the moment source.
   */
  const qmomkit::QmomMomentSource &
  get_moment_source() const
  {
    return moment_source;
  }

  /**
   * @brief Get the phase-space boundary contribution: the nucleation, or zero
   * if it is disabled.
   *
   * QMOMKit calls a source of particles that does not depend on the existing
   * particles a boundary contribution.
   *
   * @return Reference to the boundary contribution.
   */
  const qmomkit::QmomMomentBoundaryContribution &
  get_boundary_contribution() const
  {
    return boundary_contribution;
  }
#endif

private:
  /// Growth model, or nullptr if the growth is disabled
  std::unique_ptr<QMOMGrowthModelBase> growth_model;

  /// Nucleation model, or nullptr if the nucleation is disabled
  std::unique_ptr<QMOMNucleationModelBase> nucleation_model;

  /// Coalescence model, or nullptr if the coalescence is disabled
  std::unique_ptr<QMOMCoalescenceModelBase> coalescence_model;

  /// Properties of the mixture of the lipid nanoparticle production, or
  /// nullptr for the generic process
  std::unique_ptr<QMOMLipidNanoparticleMixture> lipid_mixture;

  /// Values of the scalars at the degree of freedom being evolved
  std::vector<double> local_scalars;

  /// Whether the last update_local_scalars() drove a scalar to a negative
  /// value beyond round-off
  bool has_negative_local_scalars = false;

  /// Weights and abscissas of the nodes of the phase-space quadrature, gathered
  /// for the coalescence. They are members to avoid an allocation at every
  /// call.
  mutable std::vector<double> node_weights;
  mutable std::vector<double> node_abscissas;

#ifdef LETHE_WITH_QMOMKIT
  /// Phase-space velocity of the nodes, built from the growth model
  qmomkit::PhaseSpaceVelocity phase_space_velocity;

  /// Moment source, built from the coalescence model
  qmomkit::QmomMomentSource moment_source;

  /// Boundary contribution, built from the nucleation model
  qmomkit::QmomMomentBoundaryContribution boundary_contribution;
#endif
};

#endif
