/*--------------------------------------------------------------------------*/
/*----------------------- File FrankWolfeSolver.h --------------------------*/
/*--------------------------------------------------------------------------*/
/** @file
 * Header file for the FrankWolfeSolver class, a CDASolver implementing
 * Frank-Wolfe (conditional gradient) type algorithms, ported as closely as
 * possible from the Julia package FrankWolfe.jl of
 *
 *  M. Besancon, A. Carderera, S. Pokutta "FrankWolfe.jl: A High-Performance
 *  and Flexible Toolbox for Frank-Wolfe Algorithms and Conditional
 *  Gradients" INFORMS Journal on Computing 34(5), 2611-2620, 2022
 *
 * The method is that of
 *
 *  M. Frank, P. Wolfe "An algorithm for quadratic programming" Naval
 *  Research Logistics Quarterly 3(1-2), 95-110, 1956
 *
 * whose \f$ O( 1 / k ) \f$ rate with the open-loop step \f$ 2 / ( k + 2 )
 * \f$ is proven in
 *
 *  M. Jaggi "Revisiting Frank-Wolfe: Projection-Free Sparse Convex
 *  Optimization" Proceedings of ICML 2013, PMLR 28(1), 427-435
 *
 * and the two active-set variants [see intAlgorithm] are the away-step
 * method, analysed in
 *
 *  J. Guelat, P. Marcotte "Some comments on Wolfe's 'away step'"
 *  Mathematical Programming 35(1), 110-119, 1986
 *
 * and the pairwise Frank-Wolfe method of Lacoste-Julien and Jaggi [see
 * intAlgorithm], whose value AlgBPCG is named after the blended pairwise
 * conditional gradient of
 *
 *  K. Tsuji, K. Tanaka, S. Pokutta "Pairwise Conditional Gradients without
 *  Swap Steps and Sparser Kernel Herding" Proceedings of ICML 2022
 *
 * although the latter never takes that step, and its pairwise steps between
 * two atoms are not implemented
 *
 *
 * FrankWolfeSolver attaches to a "father" Block having:
 *
 * - a FRealObjective whose Function is a C05Function (the "linking" function,
 *   of which the diagonal linearization, i.e. the gradient, is used);
 *
 * - an arbitrary number of sub-Block, which contain *all* the Variable and
 *   Constraint (the father Block has none of its own);
 *
 * - each sub-Block has a FRealObjective whose Function is a LinearFunction,
 *   a DQuadFunction or a QuadFunction.
 *
 * To each sub-Block a :Solver acts as a Linear Minimization Oracle (LMO).
 * The overall feasible region is the product of the convex hulls of the
 * sub-Block feasible regions (integrality in the sub-Block is ignored).
 *
 * By a single parameter (intCvxComb) the solver can solve, at no extra oracle
 * cost, either the genuine composite objective over that feasible region or
 * the stronger Dantzig-Wolfe / perspective-cut relaxation of it; see the
 * GENERAL NOTES of the class and the intCvxComb parameter.
 *
 * The direction is the one the by-the-book method uses, i.e., the gradient of
 * the linking function at the current iterate is what the LMO is given, which
 * reduces the function to its first-order model and ignores every other piece
 * of information about it. Formulae that instead pass the solution of a small
 * stabilized master problem, built out of the first-order information already
 * at hand and having the by-the-book choice as the special case in which one
 * linearization alone is kept, are those of
 *
 *  A. Frangioni, F. Rinaldi "Bundle-inspired Direction Formulae for
 *  Conditional Gradient Methods", draft
 *
 * Those formulae, in the notation of this solver, are the following. Write
 * \f$ \bar{x}^k \f$ for the current iterate, \f$ \bar{g}^k =
 * \nabla f( \bar{x}^k ) \f$ for the gradient of the linking function there,
 * \f$ \bar{x}^{k-1} \f$ and \f$ \bar{g}^{k-1} \f$ for the same at the
 * previous iterate, and \f$ x^k \f$ and \f$ g^k \f$ for the vertex the
 * oracle has returned and the gradient there. The translated function
 * \f[ h^k( d ) = f( \bar{x}^k + d ) - f( \bar{x}^k ) \f]
 * has \f$ h^k( 0 ) = 0 \f$ and, by convexity, is bounded below by each of
 * the three linear functions
 * \f[ \bar{l}^k( d ) = \bar{g}^k d \quad , \quad
 *     \bar{l}^{k-1}( d ) = \bar{g}^{k-1} d - \bar{\alpha}^{k-1} \quad ,
 *     \quad l^k( d ) = g^k d - \alpha^k \f]
 * whose constants are the linearization errors at the current iterate,
 * \f[ \bar{\alpha}^{k-1} = f( \bar{x}^k ) - f( \bar{x}^{k-1} )
 *      - \bar{g}^{k-1} ( \bar{x}^k - \bar{x}^{k-1} ) \quad , \quad
 *     \alpha^k = f( \bar{x}^k ) - f( x^k ) - g^k ( \bar{x}^k - x^k ) \f]
 * both non-negative, the first one being 0 for the gradient taken at the
 * iterate itself. The by-the-book method keeps \f$ \bar{l}^k \f$ alone; the
 * piecewise-linear model
 * \f$ \check{h}^k( d ) = \max \{ \bar{l}^k( d ) , \bar{l}^{k-1}( d ) ,
 * l^k( d ) \} \leq h^k( d ) \f$ uses all of them, and a stabilizing term
 * makes it into the master problem
 * \f[ \min \{ v + \frac{1}{2t} \| d \|^2 \; : \;
 *     v \geq \bar{g}^k d \; , \;
 *     v \geq \bar{g}^{k-1} d - \bar{\alpha}^{k-1} \; , \;
 *     v \geq g^k d - \alpha^k \} \f]
 * a convex quadratic program in the direction \f$ d \f$ and one further
 * variable. Its dual is the problem of finding the convex multipliers
 * \f$ \theta \f$ that minimize
 * \f[ \bar{\alpha}^{k-1} \bar{\theta}^{k-1} + \alpha^k \theta^k
 *     + \frac{t}{2} \| \bar{g}^{k-1} \bar{\theta}^{k-1} + g^k \theta^k
 *     + \bar{g}^k \bar{\theta}^k \|^2 \f]
 * and the two are tied by \f$ d_*^k = - t z_*^k \f$, with
 * \f[ z_*^k = \bar{g}^{k-1} \bar{\theta}^{k-1} + g^k \theta^k
 *             + \bar{g}^k \bar{\theta}^k \quad , \quad
 *     \alpha_*^k = \bar{\alpha}^{k-1} \bar{\theta}^{k-1}
 *                   + \alpha^k \theta^k \f]
 * so that \f$ z_*^k \in \partial_{\alpha_*^k} f( \bar{x}^k ) \f$: what
 * the oracle is given is an approximate subgradient of the linking function
 * at the current iterate, and a positive multiple of a direction is the same
 * direction for it. The by-the-book choice is the feasible special case
 * \f$ \bar{\theta}^k = 1 \f$, i.e., \f$ z_*^k = \bar{g}^k \f$.
 *
 * The stabilization decides between the two ends: the larger \f$ t \f$ is,
 * the more the norm weighs and the more the direction is the least-norm
 * combination of the gradients at hand, whatever their linearization errors;
 * the smaller it is, the more those errors matter, and as \f$ t \to 0 \f$
 * the gradient is recovered. Since \f$ z_*^k \f$ is an approximate
 * subgradient of the same kind as the pieces it combines, it can take their
 * place in the model of the next iteration without changing the solution of
 * the master, which is what allows keeping a bundle of any size and
 * compressing it to one pair.
 *
 * Of this, intFWDirection == eDirBundle implements the two pieces
 * \f$ ( \bar{g}^k , 0 ) \f$ and
 * \f$ ( \bar{g}^{k-1} , \bar{\alpha}^{k-1} ) \f$, for which the master
 * is solved in closed form: with \f$ d = \bar{g}^{k-1} - \bar{g}^k \f$,
 * \f[ \bar{\theta}^{k-1} = \min \{ 1 , \max \{ 0 ,
 *      - ( t \, \bar{g}^k d + \bar{\alpha}^{k-1} ) /
 *        ( t \| d \|^2 ) \} \} \f]
 * and \f$ z_*^k = \bar{g}^k + \bar{\theta}^{k-1} d \f$. Neither piece
 * costs an evaluation: both are information the method has already paid for.
 *
 * Whatever the direction, the vertex \f$ w^k \f$ the oracle returns for
 * \f$ z_*^k \f$ gives the bound
 * \f$ f( \bar{x}^k ) - f_* \leq U^k = z_*^k ( \bar{x}^k - w^k )
 *      + \alpha_*^k \f$, but the step towards \f$ w^k \f$ need not
 * decrease \f$ f \f$ as much as \f$ U^k \f$ promises, nor at all. With
 * dblFWAccept \f$ = \eta \in ( 0 , 1 ) \f$ the step is taken only if
 * \f[ \bar{g}^k ( \bar{x}^k - w^k ) \geq \eta \, U^k \f]
 * and otherwise the oracle is asked again in the same iteration, with the
 * gradient, whose vertex the step is then taken towards. Every step then
 * keeps a fraction \f$ \eta \f$ of a bound on the distance from the
 * optimum, which is what gives the \f$ O( 1 / k ) \f$ rate of the
 * by-the-book method to the bundle directions too (the single-shot bundle
 * Frank-Wolfe method of a draft of G. Iommazzo, F. Rinaldi and A. Frangioni,
 * not yet published, of which eDirAggregate, eDirPrimalDual, eRejCorrect
 * and intFWBestLB are refinements too). The test costs
 * nothing when it passes and one call to the oracle when it fails. When the
 * refused direction still decreases the function, intFWOnReject can replace
 * it with the combination of it and of the gradient that the test is known
 * to pass, at the same cost; and intFWBestLB makes the test, and the stop,
 * use the best lower bound on the optimum found so far in place of the one
 * of the iteration, which accepts at least the same directions.
 *
 * See FrankWolfeSolver/frank-wolfe-design.md for the full design.
 *
 * \author Antonio Frangioni \n
 *         Dipartimento di Informatica \n
 *         Universita' di Pisa \n
 *
 * \author Donato Meoli \n
 *         Dipartimento di Informatica \n
 *         Universita' di Pisa \n
 *
 * \copyright &copy; by Antonio Frangioni, Donato Meoli
 */
/*--------------------------------------------------------------------------*/
/*----------------------------- DEFINITIONS --------------------------------*/
/*--------------------------------------------------------------------------*/

#ifndef __FrankWolfeSolver
 #define __FrankWolfeSolver
                      /* self-identification: #endif at the end of the file */

/*--------------------------------------------------------------------------*/
/*------------------------------ INCLUDES ----------------------------------*/
/*--------------------------------------------------------------------------*/

#include "CDASolver.h"

#include "Block.h"

#include "FRealObjective.h"

#include "C05Function.h"

#include "Solution.h"

#include <exception>

#include "MasterProblemBlock.h"

#include <tuple>

#include <vector>

/*--------------------------------------------------------------------------*/
/*----------------------------- NAMESPACE ----------------------------------*/
/*--------------------------------------------------------------------------*/

/// namespace for the Structured Modeling System++ (SMS++)
namespace SMSpp_di_unipi_it {

/*--------------------------------------------------------------------------*/
/*-------------------------- FORWARD DECLARATIONS --------------------------*/
/*--------------------------------------------------------------------------*/

 class LinearFunction;   ///< the linear objective case
 class DQuadFunction;    ///< the (diagonal) quadratic objective case (also
                         ///< Quad)
 class QuadFunction;     ///< the full (off-diagonal) quadratic objective case

/*--------------------------------------------------------------------------*/
/*-------------------------- CLASS FrankWolfeSolver ------------------------*/
/*--------------------------------------------------------------------------*/
/*--------------------------- GENERAL NOTES --------------------------------*/
/*--------------------------------------------------------------------------*/
/// a CDASolver implementing Frank-Wolfe type algorithms
/** The FrankWolfeSolver class derives from CDASolver and implements the
 * Frank-Wolfe (conditional gradient) family of algorithms, ported from the
 * Julia package FrankWolfe.jl: the "vanilla" Frank-Wolfe algorithm and the
 * two active-set variants, Away-step and Pairwise [see intAlgorithm],
 * all three taking the direction selected by intFWDirection.
 *
 * The solver minimizes the "composite" objective
 * \f[
 *  F( x ) = f( x ) + \sum_j h_j( x_j ) \quad , \quad
 *  h_j( y ) = \alpha \, c_j y + \beta \, q_j( y )
 * \f]
 * over \f$ X = \prod_j \mathrm{conv}( X_j ) \f$, the product of the convex
 * hulls of the sub-Block feasible regions, where \f$ f \f$ is the
 * C05Function of the father Block (linearized at each iteration) and
 * \f$ h_j \f$ is the part of the objective of the sub-Block j kept exactly
 * in its oracle, \f$ c_j \f$ and \f$ q_j \f$ being its original linear and
 * quadratic terms. The pair \f$ ( \alpha , \beta ) \f$ is selected by
 * intLMOObj; see that parameter.
 *
 * TWO PROBLEMS AT NO EXTRA COST (intCvxComb)
 *
 * A qualifying feature of this solver is that, by the choice of a single
 * algorithmic parameter (intCvxComb) and at essentially no extra cost, it can
 * solve either of two distinct problems over the same feasible set X:
 *
 * \f[
 *  ( P1 ) \quad \min \Bigl\{ f( x ) + \sum_j h_j( x_j ) \; : \;
 *                           x \in X \Bigr\}
 * \f]
 * \f[
 *  ( P2 ) \quad \min \Bigl\{ f\Bigl( \sum_k \lambda_k v^k \Bigr)
 *   + \sum_j \sum_k \lambda_k h_j( v^k_j ) \; : \; \lambda \geq 0 \; , \;
 *   \sum_k \lambda_k = 1 \Bigr\}
 * \f]
 * where the \f$ v^k \f$ are vertices of X (the oracle outputs) and
 * \f$ \lambda \f$ is a convex combination. (P1) evaluates each sub-Block
 * cost \f$ h_j \f$ at the (generally fractional) iterate \f$ x_j \f$; (P2)
 * accounts it as the convex combination of the vertex costs, i.e., it
 * replaces \f$ h_j \f$ by its convex envelope over the vertices.
 *
 * Let \f$ F_1 \f$ and \f$ F_2 \f$ be the two objectives as functions of
 * \f$ x \in X \f$: they agree on the vertices of X (where the convex
 * combination is trivial) and, by convexity of \f$ h_j \f$ (Jensen's
 * inequality \f$ \sum_k \lambda_k h_j( v^k_j ) \geq h_j( \sum_k \lambda_k
 * v^k_j ) \f$), \f$ F_2( x ) \geq F_1( x ) \f$ inside X, \f$ F_2 \f$ being
 * the convex envelope of \f$ F_1 \f$. Hence the value of (P2) is at least
 * that of (P1): (P2) is the *stronger* relaxation. They coincide when all
 * \f$ h_j \f$ are affine, but not only then: for any convex \f$ h_j \f$
 * they also coincide when each \f$ X_j \f$ is convex.
 *
 * (P2) is precisely the Dantzig-Wolfe / simplicial-decomposition bound: FW
 * generates the columns (sub-Block vertices) and the master recombines them
 * with their true costs. When \f$ \mathrm{conv}( X_j ) \f$ is the convex
 * hull of the integer solutions of a sub-Block and \f$ h_j \f$ is a
 * convex-quadratic cost, (P2) is exactly the value of the perspective
 * reformulation / perspective-cut (P/C) bound of that sub-Block, so that the
 * solver can be used as a decomposition alternative to an explicit DW / P-C
 * reformulation.
 *
 * What makes it free: the oracle (LMO) is *identical* in the two modes, as
 * it always returns vertices accounting for the exact \f$ h_j \f$. Only the
 * value/gap/line-search bookkeeping differs. In (P2) the sub-Block term is
 * the convex combination of vertex costs, which is *linear* in the step
 * \f$ \gamma \f$ (in the active-set variants it is just \f$ \sum_i
 * \lambda_i c_i \f$, \f$ c_i \f$ being the cost of the atom i, a quantity
 * already cached per atom), so the exact line search reduces to the
 * father-only quadratic case; in (P1) the sub-Block term is
 * \f$ h_j( x_j( \gamma ) ) \f$, nonlinear in \f$ \gamma \f$ when
 * \f$ h_j \f$ is nonlinear. Because the *iterates* are driven by the line
 * search, the two modes follow different trajectories and converge to the two
 * different optima -- it is not a mere change of the reported value.
 *
 * intCvxComb selects the mode: eObjCvxComb (the default) solves (P2),
 * eObjAtX solves (P1). See that parameter for the (v1) line-search caveat. */

class FrankWolfeSolver : public CDASolver
{

/*--------------------------------------------------------------------------*/
/*----------------------- PUBLIC PART OF THE CLASS -------------------------*/
/*--------------------------------------------------------------------------*/

 public:

/*--------------------------------------------------------------------------*/
/*---------------------------- PUBLIC TYPES --------------------------------*/
/*--------------------------------------------------------------------------*/
/** @name Public types
 *  @{ */

 using Index = Block::Index;  ///< import Index from Block

 /// how the sub-Block objectives enter the problem (value of int_FWSlv_LMOObj)
 enum lmo_obj_type {
  LMOLinear = 0 ,  ///< \f$ ( \alpha , \beta ) = ( 0 , 0 ) \f$
                   /**< the oracle minimizes \f$ g_j v_j \f$, \f$ g_j \f$
                    * being the gradient of \f$ f \f$ w.r.t. \f$ x_j \f$:
                    * a pure LP/MILP */
  LMOQuad   = 1 ,  ///< \f$ ( \alpha , \beta ) = ( 0 , 1 ) \f$
                   /**< the oracle minimizes
                    * \f$ g_j v_j + q_j( v_j ) \f$ */
  LMOFull   = 2    ///< \f$ ( \alpha , \beta ) = ( 1 , 1 ) \f$
                   /**< the oracle minimizes
                    * \f$ ( c_j + g_j ) v_j + q_j( v_j ) \f$ */
  };

 /// which line search to use (value of int_FWSlv_LineSearch)
 enum line_search_type {
  LSAuto     = 0 , ///< exact if the father objective is quadratic, else
                   ///< agnostic
  LSAgnostic = 1 , ///< the open-loop rule \f$ \gamma = 2 / ( k + 2 ) \f$
                   ///< at iteration k [Jaggi 2013]
  LSExact    = 2 , ///< exact line search (needs a quadratic total objective)
  LSFixed    = 3   ///< the fixed step dblFWStep
  };

 /// where the iterates start from (value of intInitPoint)
 enum init_point_type {
  eInitLMO   = 0 , ///< the vertex the oracle gives at the current point
  eInitBlock = 1   ///< the current values of the Variable of the Block
  };

 /// which direction the oracle is given (value of intFWDirection)
 enum direction_type {
  eDirGradient = 0 ,  ///< the gradient at the current iterate
  eDirBundle   = 1 ,  ///< the master of two pieces, solved in closed form
  eDirBundleMP = 2 ,  ///< the master of a bundle, a MasterProblemBlock
  eDirAggregate = 3 , ///< the current piece and the aggregate of the older
  eDirPrimalDual = 4  ///< the same, the master bounding the gap [see below]
  };

 /// what a refused bundle direction is replaced by (value of intFWOnReject)
 enum reject_type {
  eRejGradient = 0 ,  ///< the gradient, i.e. the by-the-book step
  eRejCorrect  = 1 ,  ///< the combination of the two that passes the test
  eRejStay     = 2    ///< no step, the oracle not asked again [eDirPrimalDual]
  };

/*--------------------------------------------------------------------------*/
 /// which pieces the master problem of eDirBundleMP keeps (intFWCutPolicy)
 enum cut_policy_type {
  eCutOldest   = 0 ,  ///< the newest ones, the oldest making room
  eCutRelevant = 1    ///< the active and the tightest ones, out of a pool
  };

/*--------------------------------------------------------------------------*/
 /// which Frank-Wolfe variant to run (value of intAlgorithm)
 enum algo_type {
  AlgVanilla  = 0 , ///< vanilla Frank-Wolfe (no active set)
  AlgAwayStep = 1 , ///< Away-step Frank-Wolfe (with active set)
  AlgBPCG     = 2   ///< pairwise steps between the oracle vertex and the
                    ///< away atom (with active set) [see intAlgorithm]
  };

 /// how the sub-Block objective is accounted in the value (value of
 /// intCvxComb)
 /** Selects which of two distinct (but closely related) problems the solver
  * actually solves; see intCvxComb and the GENERAL NOTES for the full
  * discussion. The two coincide when the sub-Block objectives are linear. */
 enum cvx_comb_type {
  eObjAtX     = 0 , ///< sub-Block cost evaluated at the (fractional) iterate
                    ///< \f$ x_j \f$
  eObjCvxComb = 1   ///< sub-Block cost as the convex combination of vertex
                    ///< costs
  };

 /// how Modification from the sub-Block are handled (value of intHandleMod)
 enum handle_mod_type {
  eModReset = 0 , ///< any sub-Block Modification triggers a full re-analysis
                  ///< of the cached structure (simple, always correct)
  eModFine  = 1   ///< categorize each Modification and update only the
                  ///< affected cached information (cheaper, keeps more across
                  ///< re-solves)
  };

/** @} ---------------------------------------------------------------------*/
/*--------------------- PUBLIC PARAMETERS ----------------------------------*/
/*--------------------------------------------------------------------------*/
/** @name Public parameters of FrankWolfeSolver
 *  @{ */

 /// public enum "extending" int_par_type_CDAS to FrankWolfeSolver
 /** Parameter names drop the redundant "FWSlv" infix: being inside the
  * ComputeConfig of a FrankWolfeSolver, it is obvious that they are its own
  * (unlike LagrangianDualSolver, whose names disambiguate the redirect to its
  * single inner Solver, a mechanism that does not apply here). */
 enum int_par_type_FWSlv {
  intLMOObj = intLastParCDAS ,
  ///< how the sub-Block objectives enter the problem
  /**< Selects how the sub-Block FRealObjective enters the problem; one of the
   * lmo_obj_type values: LMOLinear (default), LMOQuad, LMOFull. */

  intLineSearch ,
  ///< which line search to use
  /**< One of the line_search_type values: LSAuto (default), LSAgnostic,
   * LSExact, LSFixed; the last one takes the step dblFWStep at every
   * iteration (no larger than the largest one the active-set variants
   * allow), which is what a nonconvex linking function may want, the
   * open-loop rule being made for the convex ones. */

  intLMOSlvr ,
  ///< index of the registered :Solver of each sub-Block to use as its LMO
  /**< For each sub-Block, FrankWolfeSolver uses, as its Linear Minimization
   * Oracle, the :Solver registered to it at this position (in
   * get_registered_solvers()). Default 0, i.e. the first registered :Solver.
   * It is the caller's / configuration's responsibility that an appropriate
   * :Solver is registered to each sub-Block (else compute() throws).
   *
   * v1.1 TODO: turn this into a vint_LMOSlvr parameter (one index per LMO; a
   * vector shorter than the number of LMO leaves the rest at the default 0; an
   * empty vector, the default, leaves all of them at 0). */

  intAlgorithm ,
  ///< which Frank-Wolfe variant to run
  /**< One of the algo_type values: AlgVanilla (default), AlgAwayStep,
   * AlgBPCG. The vanilla method moves from \f$ x \f$ towards the vertex
   * \f$ w \f$ of the oracle, \f$ x \leftarrow x + \gamma ( w - x ) \f$.
   * The other two keep \f$ x = \sum_{a \in S} \lambda_a a \f$ as a convex
   * combination of an active set S of vertices (the atoms), and may also
   * take weight away from the atom \f$ a^- \in S \f$ that is worst for the
   * gradient g, i.e., the one maximizing \f$ g a \f$: AlgAwayStep takes
   * either the step towards w, \f$ \gamma \in [ 0 , 1 ] \f$, or the away
   * step \f$ x \leftarrow x + \gamma ( x - a^- ) \f$,
   * \f$ \gamma \in [ 0 , \lambda_{a^-} / ( 1 - \lambda_{a^-} ) ] \f$,
   * the latter when its gap \f$ g a^- - g x \f$ exceeds the Frank-Wolfe gap
   * \f$ g x - g w \f$ [Guelat and Marcotte 1986]; AlgBPCG always takes the
   * pairwise step \f$ x \leftarrow x + \gamma ( w - a^- ) \f$,
   * \f$ \gamma \in [ 0 , \lambda_{a^-} ] \f$, which moves weight from
   * \f$ a^- \f$ to w. This is the pairwise Frank-Wolfe step of
   *
   *  S. Lacoste-Julien, M. Jaggi "On the Global Linear Convergence of
   *  Frank-Wolfe Optimization Variants" Advances in Neural Information
   *  Processing Systems 28, 2015
   *
   * which the blended pairwise method [Tsuji, Tanaka and Pokutta 2022; see
   * the file documentation], after which AlgBPCG is named, never takes: it
   * chooses at each iteration between the step towards w and a pairwise
   * step between two atoms of S, and the latter is not implemented here. */

  intMaxAtoms ,
  ///< maximum size of the active set (0 = unbounded)
  /**< Only used by the active-set variants (AlgAwayStep, AlgBPCG). When the
   * active set would exceed this size, the least-active atoms (smallest
   * consecutive-active count, ties broken by smallest weight) are merged into
   * a single *aggregate* atom (a convex combination preserving the iterate x).
   * This cap and its rule are a choice of this implementation. 0 (the
   * default) means no bound. */

  intCvxComb ,
  ///< how the sub-Block objective is accounted: which problem to solve
  /**< Selects how the (kept-exact part of the) sub-Block objective
   * \f$ h_j \f$ enters the value/gap/line-search, hence which of two
   * distinct problems the solver solves over the same feasible set
   * \f$ X = \prod_j \mathrm{conv}( X_j ) \f$; one of the cvx_comb_type
   * values:
   *
   * - eObjAtX: each \f$ h_j \f$ is taken at the current (in general
   *   fractional) iterate \f$ x_j \f$. The solver minimizes the *genuine*
   *   composite objective \f$ F( x ) = f( x ) + \sum_j h_j( x_j ) \f$ over
   *   the convex hull X, i.e., (P1) of the class documentation.
   *
   * - eObjCvxComb (default): each \f$ h_j \f$ is replaced by its *convex
   *   envelope* over the sub-Block vertices, i.e., the sub-Block cost is
   *   accounted as the convex combination \f$ \sum_k \lambda_k h_j( v^k_j )
   *   \f$ of the oracle-returned vertices (the \f$ \lambda \f$ being the
   *   very weights with which the iterate is built), i.e., (P2). This is
   *   the Dantzig-Wolfe / "disaggregated" relaxation: when \f$ h_j \f$ is
   *   a convex function but \f$ \mathrm{conv}( X_j ) \f$ is the convex hull
   *   of integer points, this is exactly the value that an explicit
   *   Dantzig-Wolfe reformulation yields, and for a separable
   *   convex-quadratic sub-Block cost it coincides with the perspective
   *   reformulation / perspective-cut (P/C) bound.
   *
   * The two coincide when all sub-Block objectives are linear; they may
   * differ for nonlinear (e.g., quadratic) \f$ h_j \f$, where convexity
   * (Jensen's inequality) gives
   * \f[
   *  \sum_k \lambda_k h_j( v^k_j ) \geq h_j\Bigl( \sum_k \lambda_k v^k_j
   *  \Bigr)
   * \f]
   * so the value of eObjCvxComb is at least that of eObjAtX, i.e., the DW
   * value is the *stronger* bound.
   *
   * The remarkable point is that the *oracle is identical* in the two modes
   * (it always returns vertices accounting for the exact sub-Block cost): only
   * the value/gap/line-search bookkeeping differs, and the convex-combination
   * value is linear in the step \f$ \gamma \f$ (in the active-set variants
   * it is just \f$ \sum_i \lambda_i c_i \f$, already cached per atom), so it
   * is obtained at no
   * extra oracle cost. This is the simplicial-decomposition / Dantzig-Wolfe
   * reading of Frank-Wolfe: FW generates the columns (sub-Block vertices) and
   * the master recombines them with their true costs. See the GENERAL NOTES.
   *
   * Implementation note (v1): the exact line search of eObjAtX is currently
   * available only when the sub-Block objectives are linear (where eObjAtX and
   * eObjCvxComb coincide); for nonlinear \f$ h_j \f$ the eObjAtX mode falls
   * back to the open-loop rule \f$ 2 / ( k + 2 ) \f$, so eObjCvxComb (the
   * default) is the mode to use for nonlinear sub-Block objectives. An exact
   * at-iterate line search for the nonlinear case is future work. */

  intHandleMod ,
  ///< how to handle Modification coming from the sub-Block
  /**< Selects how the solver reacts to a Modification coming from a sub-Block
   * (or the father Objective), one of the handle_mod_type values. The solver
   * processes the queued Modification lazily, at the beginning of each
   * compute(); between two compute() the sub-Block objectives are left in
   * their original state (the per-iteration scatter is undone at the end of
   * compute()), so that any external change to them is "clean".
   *
   * - eModReset (default): any such Modification triggers a full re-analysis
   *   of the cached structure (the sub-Block objective snapshots, the
   *   gradient-to-sub-Block scatter map, the father quadratic cache). Simple
   *   and always correct.
   *
   * - eModFine: each Modification is categorized and only the affected cached
   *   information is rebuilt --- a father-Objective change re-caches the
   *   father quadratic structure only; a sub-Block-Objective change
   *   re-snapshots its linear coefficients only; a change of the *variables*
   *   (or an NBModification) still triggers a full re-analysis; a change to
   *   the sub-Block feasible region needs no action here (the active set is
   *   rebuilt from scratch each compute()).
   *
   * Note: the finer handling becomes more valuable once the active set is
   * warm-started across compute() (so that atoms persist and may need a
   * feasibility re-check); v1 cold-starts each compute(), so the two modes
   * differ only in how much of the (cheap) structural cache is rebuilt. */

  intFWDirection ,
  ///< which direction the solver gives the oracle
  /**< Selects what is passed to the LMO in place of the objective, one of the
   * direction_type values:
   *
   * - eDirGradient (default): the gradient of the linking function at the
   *   current iterate, i.e. the by-the-book method, which reduces the
   *   function to its first-order model at that point;
   *
   * - eDirBundle: the solution of a stabilized master problem built out of
   *   the first-order information already at hand, i.e. the current gradient
   *   (whose linearization error at the current iterate is 0) together with
   *   the one of the previous iterate, carried forward with its error. The
   *   direction is then a convex combination of the two, hence an approximate
   *   subgradient of the linking function at the current iterate, and the
   *   weight of the older one grows with dblFWt. eDirGradient is the special
   *   case in which that weight is 0, which is what dblFWt = 0 gives;
   *
   * - eDirBundleMP: the same master problem built out of a bundle of
   *   intFWBundleSize pieces, kept and solved by a MasterProblemBlock whose
   *   Solver strFWMPBCfg gives;
   *
   * - eDirAggregate: the same master problem of two pieces solved in closed
   *   form, the older piece being not the gradient of the previous iterate
   *   but the aggregate of all the older ones, i.e. the combination of them
   *   that the master of the previous iteration has chosen, which takes the
   *   place of the bundle it summarizes. Since a convex combination of
   *   linearizations of a convex function is still below it, the aggregate
   *   is a valid piece, and it carries the information of the whole history
   *   in a vector and a constant. It needs the test of dblFWAccept, however
   *   small: a direction that does not decrease the function gives a null
   *   step, after which the aggregate and its error shrink by the same
   *   factor and the master chooses the same direction again, so that
   *   without the test the method may stay at the same iterate for good.
   *
   * - eDirPrimalDual: the primal-dual bundle Frank-Wolfe method of the
   *   draft of Iommazzo, Rinaldi and Frangioni [see the file
   *   documentation], whose master problem of the same two pieces minimizes
   *   an upper bound on the gap the direction gives instead of the
   *   stabilized one. With \f$ a \f$ the aggregate, \f$ w_a \f$ the vertex
   *   the oracle has given for it, \f$ \sigma \f$ its error at the current
   *   iterate \f$ x \f$, \f$ g \f$ the gradient and, for the sub-Block j,
   *   \f$ \kappa_j \f$ the constant for which
   *   \f[
   *    a_j ( v_j - w_{a,j} ) \geq \frac{ \kappa_j }{ 2 }
   *    \| v_j - w_{a,j} \|^2
   *   \f]
   *   for every \f$ v_j \f$ of its feasible region, and \f$ D_j \f$ the
   *   diameter of that region, the master is
   *   \f[
   *    \min \Bigl\{ ( 1 - \mu ) \sigma + ( a + \mu ( g - a ) ) ( x - w_a )
   *     + \sum_j \psi_j( \mu \| g_j - a_j \| ) \; : \;
   *     \mu \in [ 0 , 1 ] \Bigr\}
   *   \f]
   *   with
   *   \f[
   *    \psi_j( r ) = \max \Bigl\{ r s - \frac{ \kappa_j }{ 2 } s^2 \; : \;
   *    s \in [ 0 , D_j ] \Bigr\}
   *   \f]
   *   which is \f$ r^2 / ( 2 \kappa_j ) \f$ for \f$ r \leq \kappa_j D_j \f$
   *   and \f$ r D_j - \kappa_j D_j^2 / 2 \f$ past it, so that each term
   *   stays finite as \f$ \kappa_j \to 0 \f$; and \f$ \mu = 0 \f$, i.e.,
   *   the aggregate alone, gives back the bound it gave before: the bound
   *   \f$ f( x ) - U \f$ of the iteration never decreases. The cap by
   *   \f$ D_j \f$ and the constants of a box below are our construction,
   *   the draft giving \f$ \psi_j( r ) = r^2 / ( 2 \kappa_j ) \f$ for a
   *   strongly convex region (e.g., a ball): the maximum over
   *   \f$ s \in [ 0 , D_j ] \f$ is still an upper bound, since
   *   \f$ \| v_j - w_{a,j} \| \leq D_j \f$ for every \f$ v_j \f$ of the
   *   region. The
   *   step towards the vertex is taken if it passes the test of
   *   dblFWAccept; otherwise intFWOnReject says what is done, and the
   *   direction the oracle is asked with last becomes the aggregate the
   *   next master starts from. Under eRejStay the iterate stays where it
   *   is (also when the step does not decrease the function, whatever
   *   dblFWAccept), nothing is evaluated anew and the oracle is not asked
   *   again, the refused direction being the aggregate. The constants are
   *   known for a sub-Block whose feasible region is a Euclidean ball of
   *   radius \f$ R_j \f$, where \f$ \kappa_j = \| a_j \| / R_j \f$, and for
   *   a box, a product of intervals \f$ [ l_i , u_i ] \f$ each with its own
   *   constant \f$ \kappa_i = 2 | a_i | / ( u_i - l_i ) \f$ (since on an
   *   interval the vertex \f$ w_i \f$ is the end minimizing \f$ a_i v_i \f$
   *   and \f$ a_i ( v_i - w_i ) = | a_i | | v_i - w_i | \geq | a_i | ( v_i -
   *   w_i )^2 / ( u_i - l_i ) \f$), \f$ a \f$ being there the vector the
   *   oracle is given, i.e. the aggregate plus the linear cost of the
   *   sub-Block when intLMOObj is LMOFull. This direction needs every
   *   sub-Block to be one of the two, with no nested Block and an oracle
   *   of a linear function (a sub-Block with a quadratic objective only
   *   under LMOLinear): a ball is one FRowConstraint on a DQuadFunction
   *   with all its quadratic coefficients equal and positive and no finite
   *   bound on the Variable, a box is finite bounds on all the Variable the
   *   linking function has in the sub-Block and nothing else. It needs
   *   intAlgorithm AlgVanilla. The constants of a box vanish along the
   *   coordinates whose optimal value is inside their interval, the
   *   gradient being 0 there, and the theory, which asks
   *   \f$ \kappa_j > 0 \f$, no longer holds: the terms of those coordinates
   *   are then linear in \f$ \mu \f$.
   *
   * The information the second mode uses is the one the method has already
   * paid for: no evaluation is added [see the file documentation for where
   * these formulae come from]. */

  intFWBundleSize ,
  ///< how many pieces the master problem of eDirBundleMP keeps
  /**< The size of the bundle of pairs (gradient, linearization error) that
   * the master problem of intFWDirection == eDirBundleMP is built on. With 2
   * it is the master that eDirBundle solves in closed form, which is how the
   * two are checked against each other; the larger it is, the more of the
   * information the method has produced the direction is drawn from. Has no
   * effect under the other directions. Default 10. */

  intInitPoint ,
  ///< where the iterates start from
  /**< One of the init_point_type values: eInitLMO (default), the vertex the
   * oracle gives with the gradient at the current values of the Variable,
   * or eInitBlock, those values themselves, which must then be a point of
   * the feasible region, e.g., an interior one found beforehand; it is only
   * available with AlgVanilla, the active-set variants starting from a
   * vertex. A warm start [see intHandleMod] takes precedence over both. */

  intFWOnReject ,
  ///< what a bundle direction refused by dblFWAccept is replaced by
  /**< One of the reject_type values. With eRejGradient (default) the oracle
   * is asked again with the gradient, i.e. the step is the by-the-book one.
   * With eRejCorrect, when the refused direction \f$ z \f$ still decreases
   * the function (\f$ 0 < G < \eta U \f$, \f$ G \f$ being the decrease the
   * gradient \f$ g \f$ promises towards the vertex of \f$ z \f$, \f$ U \f$
   * the bound \f$ z \f$ gives and \f$ \eta \f$ = dblFWAccept), the oracle is
   * asked with the combination \f$ ( 1 - \lambda ) g + \lambda z \f$
   * instead, with
   * \f[
   *  \lambda = \frac{ ( 1 - \eta ) G }{ \eta ( U - G ) }
   * \f]
   * whose step is known to pass the test (the correction of the draft of
   * Iommazzo, Rinaldi and Frangioni [see the file documentation]); when it
   * does not decrease the function, the gradient is taken as in the first
   * case. Either way the cost is one more call to the oracle, and no further
   * master problem. With eRejStay, only under eDirPrimalDual, no step is
   * taken and the oracle is not asked again [see eDirPrimalDual]; elsewhere
   * it is eRejGradient. Has no effect when dblFWAccept is 0. */

  intFWBestLB ,
  ///< whether the best bound found so far replaces the one of the iteration
  /**< With 0 (default) the stopping test and the test of dblFWAccept use
   * the bound \f$ U \f$ the direction of the current iteration gives. With 1
   * they use \f$ U' = f( x ) - f_{lb} \f$, \f$ f_{lb} = \max_h \{ f( x^h ) -
   * U^h \} \f$ being the best lower bound on the optimum found so far in
   * this compute() (the smallest upper bound, for a maximization):
   * \f$ U' \leq U \f$, so that the test accepts at least the directions it
   * accepted before and the method may stop sooner, and get_lb() reports
   * \f$ f_{lb} \f$. */

  intFWCutPolicy ,
  ///< how the pieces of the master problem of eDirBundleMP are chosen
  /**< One of the cut_policy_type values. With eCutOldest (default) the
   * master keeps the intFWBundleSize newest pieces, the oldest making room
   * for the gradient of the current iterate. With eCutRelevant the pieces
   * are kept in a pool of intFWCutPool of them, and at each iteration the
   * master is given (i) the gradient of the current iterate, (ii) up to
   * intFWCutActive of the pieces with the largest weights in the previous
   * master, and (iii) as many of the others as fit in intFWBundleSize, the
   * ones with the smallest linearization error at the current iterate
   * first, i.e. those the master would favour as t goes to 0. When the pool
   * is full, the piece that goes is, among those that are neither the
   * current one nor had a positive weight in the previous master, the one
   * that has been given to the master the fewest times, the oldest if more
   * than one. Has no effect under the other directions. */

  intFWCutPool ,
  ///< how many pieces the pool of intFWCutPolicy == eCutRelevant keeps
  /**< The size of the pool the master problem of eDirBundleMP draws its
   * pieces from under intFWCutPolicy == eCutRelevant; 0 (default) means
   * intFWBundleSize, and a value below it is read as it. Has no effect
   * under eCutOldest. */

  intFWCutActive ,
  ///< how many pieces with a positive weight eCutRelevant keeps at least
  /**< The number of pieces with a positive weight in the previous master
   * problem, the largest first, that intFWCutPolicy == eCutRelevant gives
   * the master again, the current gradient aside; at most intFWBundleSize
   * - 1 of them are, and a negative value (default -1) means half of that,
   * rounded down. Has no effect under eCutOldest. */

  intLastParFWSlv  ///< first allowed parameter value for derived classes
  };

/*--------------------------------------------------------------------------*/
 /// public enum "extending" dbl_par_type_CDAS to FrankWolfeSolver

 enum dbl_par_type_FWSlv {
  dblFWt = dblLastParCDAS ,
  ///< how much the master problem of eDirBundle is stabilized
  /**< The weight of the squared norm in the master problem that gives the
   * direction when intFWDirection is eDirBundle. The larger it is, the more
   * the direction is the least-norm combination of the gradients at hand,
   * whatever their linearization errors; the smaller it is, the more those
   * errors matter, and with 0 the direction is the gradient at the current
   * iterate, i.e. the by-the-book method. It has no effect under
   * eDirGradient. Default 1.
   *
   * A NEGATIVE value asks for it to be taken from the problem instead: the
   * coefficient \f$ \delta \f$ of strong convexity of the father objective,
   * which for a quadratic one is the smallest eigenvalue of its Hessian
   * \f$ Q \f$, bounded below by Gershgorin's theorem,
   * \f$ \delta \geq \min_i \{ Q_{ii} - \sum_{l \neq i} | Q_{il} | \} \f$,
   * and exact when the objective is diagonal. This is the choice
   * \f$ t \approx \delta \f$ that the draft of Frangioni and Rinaldi [see
   * the file documentation] suggests, a heuristic without a proof. That
   * coefficient may well be 0, the objective being convex and not strongly
   * so, and then there is no stabilization and the direction is the
   * gradient. */

  dblFWStep ,
  ///< the step of intLineSearch == LSFixed
  /**< The step \f$ \gamma \in ( 0 , 1 ] \f$ that intLineSearch == LSFixed
   * takes at every iteration. Default 0.75. */

  dblFWAccept ,
  ///< the fraction of the bound a step of a bundle direction has to keep
  /**< The eta in [ 0 , 1 ) of the test a step towards the vertex of a
   * direction other than the gradient has to pass: the decrease the
   * gradient promises along it has to be at least eta times the bound the
   * direction gives, or else the oracle is asked again with the gradient in
   * the same iteration [see the class documentation]. With 0 the test is
   * not made and the direction is always taken. It has no effect under
   * eDirGradient. Default 0. */

  dblLastParFWSlv  ///< first allowed parameter value for derived classes
  };

/*--------------------------------------------------------------------------*/
 /// public enum "extending" str_par_type_CDAS to FrankWolfeSolver

 enum str_par_type_FWSlv {
  strFWMPBCfg = strLastParCDAS ,
  ///< the BlockSolverConfig of the Solver of the master of eDirBundleMP
  /**< The name of the file describing the BlockSolverConfig of the Solver
   * that solves the master problem of intFWDirection == eDirBundleMP, which
   * is a quadratic program. It is required by that direction, the master
   * having no Solver of its own to fall back on, and compute() throws if it
   * is not given; it has no effect under the other directions. */

  strLastParFWSlv  ///< first allowed parameter value for derived classes
  };

/** @} ---------------------------------------------------------------------*/
/*--------------------- CONSTRUCTOR AND DESTRUCTOR -------------------------*/
/*--------------------------------------------------------------------------*/
/** @name Constructor and destructor
 *  @{ */

 /// constructor: initialises the parameters to their default values
 FrankWolfeSolver( void ) : CDASolver()
 {
  v_events.resize( max_event_number() );  // the three standard event slots
  set_default_parameters();
  }

/*--------------------------------------------------------------------------*/

 /// destructor: detaches from the Block and releases all resources
 ~FrankWolfeSolver() override { set_Block( nullptr ); }

/*--------------------------------------------------------------------------*/

 /// FrankWolfeSolver supports the three standard ThinComputeInterface events
 /** eBeforeTermination (vetoable optimality stop), eEverykIteration (every
  * intEverykIt iterations) and eEveryTTime (every dblEveryTTm seconds). */
 EventID max_event_number( void ) const override { return( 3 ); }

/** @} ---------------------------------------------------------------------*/
/*-------------------------- OTHER INITIALIZATIONS -------------------------*/
/*--------------------------------------------------------------------------*/
/** @name Other initializations
 *  @{ */

 /// set the (pointer to the) father Block
 /** Validates the structure of the father Block (no own Variable/Constraint,
  * FRealObjective with a C05Function, at least one sub-Block each with a
  * Linear/DQuad/QuadFunction objective of consistent sense), snapshots the
  * sub-Block objectives, builds the gradient-to-sub-Block scatter map and
  * acquires the per-sub-Block LMO :Solver. set_Block( nullptr ) restores the
  * original sub-Block objectives and releases everything. */

 void set_Block( Block * block ) override;

/** @} ---------------------------------------------------------------------*/
/*------------------------ PARAMETER HANDLING ------------------------------*/
/*--------------------------------------------------------------------------*/
/** @name Handling the parameters of FrankWolfeSolver
 *  @{ */

 using CDASolver::set_par;  // restore the hidden overloaded methods
 using CDASolver::get_int_par;
 using CDASolver::get_dbl_par;
 using CDASolver::get_str_par;

 void set_par( idx_type par , int value ) override;

 void set_par( idx_type par , double value ) override;

/*--------------------------------------------------------------------------*/

 [[nodiscard]] idx_type get_num_int_par( void ) const override {
  return( idx_type( intLastParFWSlv ) );
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/

 [[nodiscard]] int get_dflt_int_par( idx_type par ) const override;

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/

 [[nodiscard]] int get_int_par( idx_type par ) const override;

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/

 [[nodiscard]] double get_dbl_par( idx_type par ) const override;

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/

 [[nodiscard]] double get_dflt_dbl_par( idx_type par ) const override;

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/

 void set_par( idx_type par , std::string && value ) override;

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/

 [[nodiscard]] const std::string & get_str_par( idx_type par ) const override;

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/

 [[nodiscard]] idx_type str_par_str2idx( const std::string & name )
  const override;

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/

 [[nodiscard]] const std::string & str_par_idx2str( idx_type idx )
  const override;

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/

 [[nodiscard]] idx_type int_par_str2idx( const std::string & name )
  const override;

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/

 [[nodiscard]] idx_type dbl_par_str2idx( const std::string & name )
  const override;

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/

 [[nodiscard]] const std::string & dbl_par_idx2str( idx_type idx )
  const override;

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/

 [[nodiscard]] const std::string & int_par_idx2str( idx_type idx )
  const override;

/** @} ---------------------------------------------------------------------*/
/*--------------------- METHODS FOR SOLVING THE Block ----------------------*/
/*--------------------------------------------------------------------------*/
/** @name Solving the problem encoded in the Block
 *  @{ */

 int compute( bool changedvars = true ) override;

/** @} ---------------------------------------------------------------------*/
/*---------------------- METHODS FOR READING RESULTS -----------------------*/
/*--------------------------------------------------------------------------*/
/** @name Reading the solution
 *  @{ */

 [[nodiscard]] OFValue get_var_value( void ) override;

/*--------------------------------------------------------------------------*/

 [[nodiscard]] OFValue get_lb( void ) override;

 [[nodiscard]] OFValue get_ub( void ) override;

/*--------------------------------------------------------------------------*/

 [[nodiscard]] bool has_var_solution( void ) override;

 void get_var_solution( Configuration * solc = nullptr ) override;

/*--------------------------------------------------------------------------*/
 /// tells whether a dual solution is available
 /** True iff every sub-Block LMO :Solver is a CDASolver and each of them has
  * a dual solution available; the dual solution of FrankWolfeSolver is the
  * collection of the LMO dual solutions, which at (exact) termination are
  * valid Lagrangian multipliers for the overall problem. */

 [[nodiscard]] bool has_dual_solution( void ) override;

 /// write the dual solution: pure forwarding to each LMO :Solver
 void get_dual_solution( Configuration * solc = nullptr ) override;

/** @} ---------------------------------------------------------------------*/

/*--------------------------------------------------------------------------*/
/*-------------------- PROTECTED PART OF THE CLASS -------------------------*/
/*--------------------------------------------------------------------------*/

 protected:

/*--------------------------------------------------------------------------*/
/*-------------------------- PROTECTED TYPES -------------------------------*/
/*--------------------------------------------------------------------------*/

 /// per-sub-Block bookkeeping
 struct SubBlockData {
  Block * block = nullptr;          ///< the sub-Block
  FRealObjective * obj = nullptr;   ///< its FRealObjective
  /// the weight of its Objective [see Block::set_objective_weight()]: the
  /// direction written into it is divided by it, since the LMO does not see
  /// it, and its values are multiplied by it
  Function::FunctionValue w = 1;
  Function * fun = nullptr;         ///< its objective Function
                                    ///< (Lin/DQuad/Quad)
  LinearFunction * lin = nullptr;   ///< == fun if a LinearFunction, else
                                    ///< nullptr
  DQuadFunction * dq = nullptr;     ///< == fun if a [D]QuadFunction, else
                                    ///< nullptr
  Solver * lmo = nullptr;           ///< the :Solver used as LMO

  /// snapshot of the original linear coefficients c_j (objective order)
  std::vector< Function::FunctionValue > c0;

  /// the Variable this Solver added to the Objective of the sub-Block
  /** A Variable of the father Objective that the Objective of its sub-Block
   * does not price is added to it with a zero coefficient, so that the Oracle
   * of that sub-Block sees the gradient this Solver scatters onto it; nothing
   * of the problem changes, and the addition is undone when this Solver
   * detaches [see cleanup()]. */

  std::vector< Variable * > added;

  /// objective-order indices of the variables touched by the father gradient
  std::vector< Block::Index > obj_idx;
  /// father-gradient positions matching obj_idx (parallel vector)
  std::vector< Block::Index > grad_idx;

  /// result slot: optimal value M_j(v_j) of the last LMO call
  Function::FunctionValue value = 0;
  Function::FunctionValue mx = 0;   ///< M_j(x_j) at the current iterate x
  int status = 0;                   ///< return code of the last LMO call
  bool has_v = false;               ///< whether the last LMO call has left
                                    ///< a vertex v_j [see run_LMOs()]
  std::exception_ptr excp;          ///< exception thrown by the LMO (parallel)
  };

/*--------------------------------------------------------------------------*/

 /// an active-set atom: a father Solution with its convex weight
 /** An atom is either a vertex of the product polytope (an LMO solution) or an
  * *aggregate* (a convex combination of evicted atoms, used to keep the active
  * set bounded); the two are indistinguishable except that an aggregate is not
  * an extreme point. f_val caches the father active-variable values (for
  * deduplication and aggregation); f_count is the number of consecutive
  * iterations the atom has been active (weight > 0), used to pick which atoms
  * to evict when the active set exceeds intMaxAtoms. */

 struct Atom {
  Solution * f_sol = nullptr;                       ///< the father Solution
  double f_weight = 0;                              ///< the convex weight
  std::vector< Function::FunctionValue > f_val;     ///< father active-var
                                                    ///< values
  Function::FunctionValue f_ci = 0;                 ///< the sub-Block cost at
            ///< the atom, sum_j h_j(atom_j) (the x-independent part of
            ///< <grad F, atom>); for an aggregate, the convex combination of
            ///< the merged atoms' costs, so sum_i lambda_i f_ci is the
            ///< eObjCvxComb (Dantzig-Wolfe) sub-Block cost of the iterate (see
            ///< intCvxComb)
  int f_count = 0;                                  ///< consecutive-active
                                                    ///< count
  };

/*--------------------------------------------------------------------------*/
/*------------------------- PROTECTED METHODS ------------------------------*/
/*--------------------------------------------------------------------------*/

 /// set every parameter to its default value
 void set_default_parameters( void );

 /// release everything acquired in set_Block and restore the sub-Block
 /// objectives
 void cleanup( void );

 /// (re)validate the father Objective and (re)cache its quadratic structure
 void analyze_father( void );

 /// (re)scan the sub-Block: validate, snapshot c0, build the scatter map
 void analyze_subBlocks( void );

 /// re-read the original linear coefficients c0 of every sub-Block Objective
 /// (assumes the variable structure is unchanged)
 void snapshot_c0( void );

 /// recompute the cached sub-Block cost f_ci of every active-set atom after a
 /// sub-Block-Objective change (used to keep the active set warm-started)
 void recompute_atom_costs( void );

 /// drop the active-set atoms that have become infeasible (after a change of a
 /// sub-Block feasible region), rebuilding the iterate from the survivors;
 /// resets the warm start if no atom survives
 void feasibility_check( void );

 /// restore the original sub-Block objective coefficients (c0); quiet == true
 /// issues no Modification (for teardown), else the change is propagated
 void restore_objectives( bool quiet );

 /// open the channel of the father that holds the Modification of compute()
 /** Opens a channel in the father Block and makes it the default channel of
  * the father, recording the one it replaces and the linear coefficients of
  * every sub-Block Objective. The Modification of the sub-Block still reach
  * the Solver of the sub-Block (the LMO), which sees them before the father
  * packs them, but no longer reach the other Solver of the father and of its
  * ancestors. The channel is the default one only while the costs are
  * written, not while the LMOs run [see run_LMOs()]. See compute(). */

 void open_father_channel( void );

 /// close the channel of open_father_channel(), if open
 /** Gives the father back its previous default channel, then closes the
  * channel: if the linear coefficients of every sub-Block Objective are
  * those recorded when it was opened the change is none, and the channel is
  * discarded; otherwise its content, i.e., the Modification of the last
  * scatter() and of restore_objectives(), is shipped on that default
  * channel, which brings whoever did not see the others to the state of the
  * Block. */

 void close_father_channel( void );

 /// process the Modification queued from the sub-Block (lazily, at compute());
 /// categorizes them and rebuilds the affected cached information
 void process_modifications( void );

 /// categorize a single Modification: returns a bit-mask, 0 = harmless,
 /// 1 = father Objective changed, 2 = a sub-Block Objective changed,
 /// 4 = structural change (variables/NBModification) -> full re-analysis
 char guts_of_process_modifications( const Modification * mod ) const;

 /// acquire, for each sub-Block, the LMO :Solver at index intLMOSlvr
 void acquire_LMOs( void );

 /// the direction the oracle is given, out of the information at hand
 /** With intFWDirection == eDirBundle, replaces the direction the oracle is
  * given with the solution of the stabilized master problem built out of the
  * gradient at the current iterate, whose linearization error there is 0, and
  * the one of the previous iterate carried forward with its own error; with
  * two of them the master is solved in closed form. It then records the
  * current pair as the previous one for the next iteration. Takes the value
  * of the linking function at the current iterate, and expects f_xval to hold
  * that iterate. Does nothing under eDirGradient. */

 void bundle_direction( OFValue fx );

/*--------------------------------------------------------------------------*/
 /// the same direction, taken from a MasterProblemBlock [see eDirBundleMP]
 /** Keeps a bundle of the pairs (gradient, linearization error) the method
  * has produced, in a MasterProblemBlock with one component and a proximal
  * stabilization, and takes its aggregated subgradient as the direction.
  * With a bundle of two it is the closed form of bundle_direction(), which
  * is how the two are checked against each other. */

 void master_direction( OFValue fx );

/*--------------------------------------------------------------------------*/
 /// the same direction, out of the current piece and the aggregate one
 /** Solves in closed form the master problem of the gradient at the current
  * iterate and of the aggregate piece [see eDirAggregate], whose error at the
  * iterate is computed from its vector and constant, then replaces the
  * aggregate with the combination just chosen, which is the one the next
  * iteration starts from. */

 void aggregate_direction( OFValue fx );

/*--------------------------------------------------------------------------*/
 /// the same, the master bounding the gap [see eDirPrimalDual]
 /** Solves in closed form the master problem of eDirPrimalDual, out of the
  * gradient at the current iterate, the aggregate, the vertex f_pd_w the
  * oracle has given for it and the radii f_pd_radius, then replaces the
  * aggregate with the combination just chosen. */

 void primal_dual_direction( OFValue fx );

/*--------------------------------------------------------------------------*/
 /// the ball or the box of each sub-Block [see eDirPrimalDual]
 /** Fills f_pd_radius with the radius of the Euclidean ball a sub-Block is,
  * f_pd_width with the width of the interval of each Variable of the
  * linking function in a sub-Block that is a box, and f_pd_cost with the
  * cost of the sub-Block the oracle adds to it; throws
  * std::invalid_argument if a sub-Block is neither, or its oracle does not
  * minimize a linear function. */

 void analyze_sets( void );

/*--------------------------------------------------------------------------*/
 /// replaces a refused direction with one that passes the test, if it can
 /** Under intFWOnReject == eRejCorrect, given the decrease dec the gradient
  * promises towards the vertex of the refused direction and the bound cert
  * that direction gives, with 0 < dec < cert, makes the direction the
  * combination of it and of the gradient whose step passes the test of
  * dblFWAccept, and returns true; returns false, and changes nothing,
  * otherwise [see intFWOnReject]. */

 bool correct_direction( OFValue dec , OFValue cert );

/*--------------------------------------------------------------------------*/
 /// builds the MasterProblemBlock of eDirBundleMP, once

 void build_master( void );

/*--------------------------------------------------------------------------*/
 /// drops the MasterProblemBlock of eDirBundleMP and the pool of its pieces

 void drop_master( void );

/*--------------------------------------------------------------------------*/
 /// gives the master of eDirBundleMP the pieces of intFWCutPolicy eCutRelevant
 /** The gradient g of the current iterate, whose constant is c, enters the
  * pool, which is pruned to intFWCutPool pieces; then the master is given g,
  * the active pieces and the tightest ones [see intFWCutPolicy], fx being the
  * value of the linking function at the current iterate. */

 void relevant_cuts( OFValue fx , std::vector< double > && g , double c );

/*--------------------------------------------------------------------------*/
 /// evaluate the father Objective at the current point and fill f_grad
 void evaluate_gradient( void );

 /// scatter the father gradient into the sub-Block linear objectives (mode
 /// a,b)
 void scatter( void );

 /// run all the sub-Block LMO and collect v_j and M_j(v_j) into v_sb
 /** Runs the LMOs on at most intMaxThread threads. Meanwhile the father has
  * back the default channel it had before compute(), so that the
  * Modification an LMO issues in its sub-Block (say, the constraints that a
  * :MILPSolver separates) go where they would go without FrankWolfeSolver,
  * rather than into the channel of open_father_channel(), which holds the
  * changes of the costs alone. Since a GroupModification is not
  * thread-safe, on more than one thread each sub-Block has as default
  * channel one of its own opened in the father (in the father, so that its
  * Modification still reach the Solver of the sub-Block), and the calling
  * thread ships the nonempty ones, in the order of the sub-Block, after the
  * LMOs are done; the LMOs run one after the other if a sub-Block has a
  * default channel already. */
 void run_LMOs( bool changedvars );

 /// tells whether dir is the gradient, up to the round-off of the master
 bool is_gradient( const std::vector< Function::FunctionValue > & dir ) const;

 /// writes on the log the step gamma ( from - to ) taken in the father
 /// Variable, its norm and its cosine with the previous one
 void log_step( OFValue gamma ,
                const std::vector< Function::FunctionValue > & from ,
                const std::vector< Function::FunctionValue > & to );

 /// vanilla Frank-Wolfe loop (no active set)
 int compute_vanilla( bool changedvars );

 /// Away-step / Pairwise loop (with active set)
 int compute_active_set( bool changedvars );

 /// run all handlers of the given event type and return the decisive action
 /** Invokes, in order, all the registered handlers of event type @p type
  * (an index into v_events) until one returns something other than
  * eContinue; returns that response (eForceContinue / eStopOK / eStopError),
  * or eContinue if there are no handlers or they all return eContinue. */
 int run_event( int type );

 /// sum over the sub-Block of their (modified) objective at the current point
 /// how much the master problem is stabilized [see dblFWt]
 OFValue stab_weight( void ) const;

 OFValue eval_modified_objective( void );

 /// read the father active-variable values at the current point into dst
 void capture_father_values( std::vector< Function::FunctionValue > & dst );

 /// 1/2 <d, A d> for the quadratic father, with d_p = b_p - a_p (exact LS)
 OFValue quad_form( const std::vector< Function::FunctionValue > & a ,
                    const std::vector< Function::FunctionValue > & b );

 /// release the active set (deleting the atom Solution)
 void clear_active_set( void );

 /// index of the active-set atom matching the given father values, or
 /// f_aset.size() if none (for deduplicating a new vertex)
 Index find_atom( const std::vector< Function::FunctionValue > & val ) const;

 /// if the active set exceeds intMaxAtoms, merge the least-active atoms into a
 /// single aggregate atom (a convex combination that preserves the iterate x)
 void bound_active_set( void );

/*--------------------------------------------------------------------------*/
/*------------------------- PROTECTED FIELDS -------------------------------*/
/*--------------------------------------------------------------------------*/

 // algorithmic parameters - - - - - - - - - - - - - - - - - - - - - - - - -

 int f_lmo_obj;        ///< int_FWSlv_LMOObj
 int f_line_search;    ///< int_FWSlv_LineSearch
 int f_lmo_slvr;       ///< int_FWSlv_LMOSlvr
 int f_algorithm;      ///< intAlgorithm
 int f_max_atoms;      ///< intMaxAtoms
 int f_cvx_comb;       ///< intCvxComb (eObjAtX / eObjCvxComb)
 int f_handle_mod;     ///< intHandleMod (eModReset / eModFine)
 int f_direction;      ///< intFWDirection (eDirGradient / eDirBundle / MP)

 OFValue f_t_auto;     ///< the strong convexity of the father
                       /**< The smallest eigenvalue of the Hessian of the
                        * father objective, bounded below by Gershgorin and
                        * exact when the objective is diagonal; 0 when the
                        * objective is convex and not strongly so. It is what
                        * a negative dblFWt asks for [see stab_weight()]. */

 OFValue f_sigma;      ///< the linearization error of the direction
                       /**< The sigma* that makes the direction a
                        * sigma*-subgradient of the linking function at the
                        * current iterate: 0 for the gradient, and what the
                        * bound has to be weakened by otherwise [see
                        * compute_vanilla()]. */
 double f_t;           ///< dblFWt, the stabilization of that master problem
 int f_bundle_size;    ///< intFWBundleSize, how many pieces the master keeps
 int f_init_point;     ///< intInitPoint, where the iterates start from
 double f_step;        ///< dblFWStep, the step of LSFixed
 double f_accept;      ///< dblFWAccept, the eta of the test of a direction
 int f_on_reject;      ///< intFWOnReject, what a refused direction becomes
 int f_use_best;       ///< intFWBestLB, whether the best bound is used
 OFValue f_best_bound; ///< the best bound of this compute() [see intFWBestLB]

 MasterProblemBlock * f_mpb = nullptr;
 ///< the master problem of eDirBundleMP, built once and kept

 std::string f_mpb_cfg;
 ///< strFWMPBCfg, the BlockSolverConfig of the Solver of that master

 int f_next_slot = 0;

 int f_cut_policy;     ///< intFWCutPolicy, eCutOldest or eCutRelevant
 int f_cut_pool;       ///< intFWCutPool, the size of the pool of pieces
 int f_cut_active;     ///< intFWCutActive, the active pieces kept at least

 /// a piece of the pool of intFWCutPolicy == eCutRelevant
 struct PoolCut {
  std::vector< double > g;  ///< the gradient
  double c;                 ///< the constant, f( x_i ) - < g , x_i >
  double theta = 0;         ///< the weight in the last master it was in
  int slot = -1;            ///< the slot in the master, -1 if not there
  Index n_sel = 0;          ///< how many times the master has been given it
  Index born = 0;           ///< when it entered the pool
  };

 std::vector< PoolCut > f_pool;  ///< the pool of eCutRelevant
 std::vector< bool > f_slot_used;  ///< which slots of the master are taken
 Index f_cut_count = 0;          ///< the pieces that have entered the pool
 ///< which slot of the bundle the next piece takes when it is full
 int f_max_thread;     ///< intMaxThread
 int f_max_iter;       ///< intMaxIter
 double f_max_time;    ///< dblMaxTime
 double f_rel_acc;     ///< dblRelAcc
 double f_abs_acc;     ///< dblAbsAcc
 int f_log_verb;       ///< intLogVerb (verbosity of the log)
 int f_everyk;         ///< intEverykIt (period of the eEverykIteration events)
 double f_every_t;     ///< dblEveryTTm (period of the eEveryTTime events)

 // statistics of the last compute(), for the final-summary log (intLogVerb 1)
 Index f_niter = 0;        ///< iterations performed by the last compute()
 OFValue f_last_gap = 0;   ///< final Frank-Wolfe gap of the last compute()
 Index f_n_accepted = 0;   ///< bundle directions taken in the last compute()
 Index f_n_rejected = 0;   ///< bundle directions refused in the last compute()
 Index f_n_corrected = 0;  ///< refused directions corrected [intFWOnReject]
 Index f_n_lmo = 0;        ///< calls to the LMOs in the last compute()
 Index f_n_support = 1;    ///< pieces with a positive weight in the master

 /// father values of the last step x_{k+1} - x_k, for the cosine of two
 /// consecutive steps in the per-iteration log (intLogVerb 2)
 std::vector< Function::FunctionValue > f_last_step;

 // problem structure - - - - - - - - - - - - - - - - - - - - - - - - - - - -

 bool f_max = false;           ///< true if the (father) Objective is eMax
 Index f_nsb = 0;              ///< number of sub-Block
 FRealObjective * f_obj = nullptr;  ///< the father FRealObjective
 C05Function * f_fun = nullptr;     ///< the father C05Function
 DQuadFunction * f_dq_father = nullptr;  ///< == f_fun if a [D]QuadFunction
                                         ///< (enables the exact line search)
 QuadFunction * f_quad_father = nullptr; ///< == f_fun if a QuadFunction
                                         ///< (off-diag)

 // cached (static) quadratic structure of the father, for the exact line
 // search: diagonal a_p and the off-diagonal terms ( r , c , q ), r > c
 std::vector< Function::FunctionValue > f_father_diag;
 std::vector< std::tuple< Index , Index , Function::FunctionValue > >
                                                            f_father_offdiag;

 std::vector< SubBlockData > v_sb;  ///< per-sub-Block bookkeeping

 std::vector< Function::FunctionValue > f_grad;  ///< father gradient buffer

 std::vector< Function::FunctionValue > f_bdir;
 ///< the direction of eDirBundle, when it is not the gradient itself

 const std::vector< Function::FunctionValue > * p_dir = nullptr;
 ///< what scatter() gives the oracle: f_grad, or f_bdir under eDirBundle

 std::vector< Function::FunctionValue > f_pgrad;  ///< gradient of the previous
 std::vector< Function::FunctionValue > f_pxval;  ///< iterate it was taken at
 OFValue f_pval = 0;                              ///< value of the function
                                                  ///< there

 std::vector< Function::FunctionValue > f_agg;    ///< the aggregate piece
 OFValue f_agg_b = 0;  ///< its constant: the piece is f_agg_b + < f_agg , x >

 std::vector< Function::FunctionValue > f_pd_w;
 ///< the vertex the oracle has given for f_agg [see eDirPrimalDual]

 std::vector< OFValue > f_pd_radius;
 ///< the radius of the ball of each sub-Block, 0 for a box [eDirPrimalDual]

 std::vector< OFValue > f_pd_width;
 ///< u - l for each Variable of the linking function in a box [the same]

 std::vector< OFValue > f_pd_cost;
 ///< the cost of the sub-Block the oracle adds to each of them [the same]
 std::vector< Function::FunctionValue > f_xval;  ///< father active-var values
                                                 ///< at x
 std::vector< Function::FunctionValue > f_vval;  ///< father active-var values
                                                 ///< at v

 // algorithmic state - - - - - - - - - - - - - - - - - - - - - - - - - - - -

 Solution * f_x = nullptr;     ///< the current iterate x (a father Solution)

 /// the active set: atoms with convex weights, x = sum_i w_i * atom_i;
 /// used by Away-step and BPCG (bounded by intMaxAtoms via aggregation)
 std::vector< Atom > f_aset;

 OFValue f_value = 0;          ///< F(x), best primal value found
 OFValue f_bound = 0;          ///< F(x) - gap, best bound found
 bool f_has_sol = false;       ///< whether a (primal) solution is available
 bool f_modified = false;      ///< whether the sub-Block objectives were
                               ///< modified
 Observer::ChnlName f_chnl = 0;      ///< the channel of the father in
                                     ///< compute()
 Observer::ChnlName f_old_chnl = 0;  ///< the default channel it replaced
 /// linear coefficients of each sub-Block Objective when f_chnl was opened
 std::vector< std::vector< Function::FunctionValue > > f_c_open;
 /// kOK if the last run_LMOs() has a vertex of every sub-Block, kInfeasible
 /// if a sub-Block is infeasible (=> so is the father), else the return code
 /// of an LMO that has left no vertex (say, kStopTime), kError if that is kOK
 int f_lmo_stop = kOK;

/*--------------------------------------------------------------------------*/
/*--------------------- PRIVATE PART OF THE CLASS --------------------------*/
/*--------------------------------------------------------------------------*/

 private:

/*--------------------------------------------------------------------------*/

 SMSpp_insert_in_factory_h;

/*--------------------------------------------------------------------------*/

 };  // end( class FrankWolfeSolver )

/*--------------------------------------------------------------------------*/
/*--------------------------------------------------------------------------*/

}  // end( namespace SMSpp_di_unipi_it )

/*--------------------------------------------------------------------------*/
/*--------------------------------------------------------------------------*/

#endif  /* FrankWolfeSolver.h included */

/*--------------------------------------------------------------------------*/
/*------------------- End File FrankWolfeSolver.h --------------------------*/
/*--------------------------------------------------------------------------*/
