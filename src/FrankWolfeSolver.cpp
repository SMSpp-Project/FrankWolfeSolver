/*--------------------------------------------------------------------------*/
/*---------------------- File FrankWolfeSolver.cpp -------------------------*/
/*--------------------------------------------------------------------------*/
/** @file
 * Implementation of the FrankWolfeSolver class.
 *
 * Implements the vanilla, Away-step and Pairwise Frank-Wolfe loops,
 * the two-problems value bookkeeping (intCvxComb) and the lazy handling of
 * Modification coming from the sub-Block (intHandleMod). See the class
 * documentation and FrankWolfeSolver/frank-wolfe-design.md.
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
/*------------------------------ INCLUDES ----------------------------------*/
/*--------------------------------------------------------------------------*/

#include "FrankWolfeSolver.h"

#include "FRealObjective.h"

#include "FRowConstraint.h"

#include "OneVarConstraint.h"

#include "LinearFunction.h"

#include "DQuadFunction.h"

#include "QuadFunction.h"

#include "ColVariable.h"

#include <algorithm>

#include <atomic>

#include <chrono>

#include <cmath>

#include <memory>

#include <system_error>

#include <thread>

#include <unordered_map>

/*--------------------------------------------------------------------------*/
/*-------------------------------- USING -----------------------------------*/
/*--------------------------------------------------------------------------*/

using namespace SMSpp_di_unipi_it;

/*--------------------------------------------------------------------------*/

using FunctionValue = Function::FunctionValue;

/*--------------------------------------------------------------------------*/
/*----------------------------- STATIC MEMBERS -----------------------------*/
/*--------------------------------------------------------------------------*/

SMSpp_insert_in_factory_cpp_0( FrankWolfeSolver );

/*--------------------------------------------------------------------------*/
/*------------------------- PARAMETER NAME TABLES --------------------------*/
/*--------------------------------------------------------------------------*/

static const std::vector< std::string > FWSlv_int_pars_str = {
 "intLMOObj" , "intLineSearch" , "intLMOSlvr" , "intAlgorithm" ,
 "intMaxAtoms" , "intCvxComb" , "intHandleMod" , "intFWDirection" ,
 "intFWBundleSize" , "intInitPoint" , "intFWOnReject" , "intFWBestLB" ,
 "intFWCutPolicy" , "intFWCutPool" , "intFWCutActive"
 };

/*--------------------------------------------------------------------------*/

static const std::vector< std::string > FWSlv_str_pars_str = { "strFWMPBCfg" };

/*--------------------------------------------------------------------------*/

static const std::vector< std::string > FWSlv_dbl_pars_str = {
 "dblFWt" , "dblFWStep" , "dblFWAccept"
 };

/*--------------------------------------------------------------------------*/
/*---------------------------- AUXILIARY ROUTINES --------------------------*/
/*--------------------------------------------------------------------------*/

void FrankWolfeSolver::set_default_parameters( void )
{
 f_lmo_obj     = get_dflt_int_par( intLMOObj );
 f_line_search = get_dflt_int_par( intLineSearch );
 f_lmo_slvr    = get_dflt_int_par( intLMOSlvr );
 f_algorithm   = get_dflt_int_par( intAlgorithm );
 f_max_atoms   = get_dflt_int_par( intMaxAtoms );
 f_cvx_comb    = get_dflt_int_par( intCvxComb );
 f_handle_mod  = get_dflt_int_par( intHandleMod );
 f_direction   = get_dflt_int_par( intFWDirection );
 f_sigma       = 0;
 f_t_auto      = 0;
 f_t           = get_dflt_dbl_par( dblFWt );
 f_bundle_size = get_dflt_int_par( intFWBundleSize );
 f_init_point  = get_dflt_int_par( intInitPoint );
 f_step        = get_dflt_dbl_par( dblFWStep );
 f_accept      = get_dflt_dbl_par( dblFWAccept );
 f_on_reject   = get_dflt_int_par( intFWOnReject );
 f_use_best    = get_dflt_int_par( intFWBestLB );
 f_cut_policy  = get_dflt_int_par( intFWCutPolicy );
 f_cut_pool    = get_dflt_int_par( intFWCutPool );
 f_cut_active  = get_dflt_int_par( intFWCutActive );
 f_best_bound  = 0;
 f_max_thread  = get_dflt_int_par( intMaxThread );
 f_max_iter    = get_dflt_int_par( intMaxIter );
 f_max_time    = get_dflt_dbl_par( dblMaxTime );
 f_rel_acc     = get_dflt_dbl_par( dblRelAcc );
 f_abs_acc     = get_dflt_dbl_par( dblAbsAcc );
 f_log_verb    = get_dflt_int_par( intLogVerb );
 f_everyk      = get_dflt_int_par( intEverykIt );
 f_every_t     = get_dflt_dbl_par( dblEveryTTm );
 }

/*--------------------------------------------------------------------------*/
/*--------------------------------- cleanup --------------------------------*/
/*--------------------------------------------------------------------------*/

void FrankWolfeSolver::cleanup( void )
{
 // the master problem of eDirBundleMP goes with the Block it was built for
 drop_master();

 // if the sub-Block objectives were modified, restore the original linear
 // coefficients so that the Block is left pristine

 // restore the LMO :Solver identities that were lent in acquire_LMOs
 for( auto & d : v_sb )
  if( d.lmo )
   d.lmo->set_id();

 // restore the original sub-Block objective coefficients; quiet == true (no
 // Modification issued) because cleanup() runs when detaching, typically at
 // teardown, when the other registered :Solver may already be gone (see
 // restore_objectives)
 if( f_modified )
  restore_objectives( true );

 // take back out of the sub-Block Objective the Variable that were put there
 // to give the Oracle the gradient of the father [see analyze_subBlocks()],
 // so that the Block is left as it was found; quiet, for the same reason
 // restore_objectives() is quiet here
 for( auto & d : v_sb )
  for( auto var : d.added ) {
   const Index i = d.fun->is_active( var );
   if( i >= d.fun->get_num_active_var() )
    continue;
   if( d.dq )
    d.dq->remove_variable( i , eNoMod );
   else
    d.lin->remove_variable( i , eNoMod );
   }

 v_sb.clear();
 f_grad.clear();
 f_xval.clear();
 f_vval.clear();
 f_father_diag.clear();
 f_father_offdiag.clear();
 f_obj = nullptr;
 f_fun = nullptr;
 f_dq_father = nullptr;
 f_quad_father = nullptr;
 f_nsb = 0;
 f_max = false;
 f_modified = false;

 inhibit_Modification( false );

 clear_active_set();

 delete f_x;
 f_x = nullptr;
 f_value = 0;
 f_bound = 0;
 f_has_sol = false;
 }

/*--------------------------------------------------------------------------*/

void FrankWolfeSolver::restore_objectives( bool quiet )
{
 // set every sub-Block objective's linear coefficients back to its original
 // snapshot c0, undoing the last scatter(). Called at the end of compute() (so
 // the Block is left pristine between two solves and external Modification act
 // on the original objectives) and by cleanup() at detach time.
 //
 // quiet == true issues no Modification (eNoMod): used at detach/teardown,
 // when the other registered :Solver may already be gone, so propagating the
 // change would be useless and unsafe (a possibly dangling observer). For a
 // sub-Block whose abstract-objective change is bridged to physical data (e.g.
 // ThermalUnitBlock), the physical data is then NOT restored -- harmless at
 // teardown, and re-snapshotted by set_Block on a later re-attach.
 //
 // quiet == false issues the change normally: used at the end of compute(),
 // when all the :Solver are alive, so the bridge and the LMO are correctly
 // notified, while the other :Solver of the father see it only if the
 // channel of compute() is shipped [see close_father_channel()].
 // FrankWolfeSolver itself ignores the resulting Modification because it is
 // inhibited around this call (a self-inflicted change), see compute().
 const ModParam par = quiet ? eNoMod : eModBlck;
 const bool alpha = ( f_lmo_obj == LMOFull );

 for( auto & d : v_sb ) {
  if( d.c0.empty() )
   continue;
  Index n = Index( d.c0.size() );

  // restore exactly what scatter() touched: when LMOFull updated only a subset
  // (the father-touched variables), restore that subset to c0 and leave the
  // rest (which scatter never changed) alone -- mirroring the Subset path of
  // scatter()
  if( alpha && ( d.obj_idx.size() < std::size_t( n ) ) ) {
   std::vector< Index > srt( d.obj_idx.begin() , d.obj_idx.end() );
   std::sort( srt.begin() , srt.end() );
   Function::Subset nms( srt.begin() , srt.end() );
   Function::Vec_FunctionValue nc( srt.size() );
   for( std::size_t k = 0 ; k < srt.size() ; ++k )
    nc[ k ] = d.c0[ srt[ k ] ];
   if( d.dq )
    d.dq->modify_linear_coefficients( std::move( nc ) , std::move( nms ) ,
                                      true , par );
   else
    d.lin->modify_coefficients( std::move( nc ) , std::move( nms ) , true ,
                                par );
   continue;
   }

  Function::Vec_FunctionValue nc( d.c0 );
  if( d.dq )
   d.dq->modify_linear_coefficients( std::move( nc ) ,
				     Function::Range( 0 , n ) , par );
  else
   d.lin->modify_coefficients( std::move( nc ) , Function::Range( 0 , n ) ,
                               par );
  }

 f_modified = false;
 }

/*--------------------------------------------------------------------------*/

void FrankWolfeSolver::open_father_channel( void )
{
 f_c_open.resize( v_sb.size() );
 for( Index j = 0 ; j < v_sb.size() ; ++j ) {
  const auto & d = v_sb[ j ];
  const Index n = d.fun->get_num_active_var();
  auto & c = f_c_open[ j ];
  c.resize( n );
  for( Index i = 0 ; i < n ; ++i )
   c[ i ] = d.dq ? d.dq->get_linear_coefficient( i )
                 : d.lin->get_coefficient( i );
  }

 f_old_chnl = f_Block->get_default_channel();
 f_chnl = f_Block->open_channel();
 f_Block->set_default_channel( f_chnl );
 }

/*--------------------------------------------------------------------------*/

void FrankWolfeSolver::close_father_channel( void )
{
 if( ! f_chnl )
  return;

 const auto chnl = f_chnl;
 f_chnl = 0;

 // the change is none if every linear coefficient is back to its value when
 // the channel was opened (which restore_objectives() gives, unless it has
 // been prevented from completing)
 bool same = ( f_c_open.size() == v_sb.size() );
 for( Index j = 0 ; same && ( j < v_sb.size() ) ; ++j ) {
  const auto & d = v_sb[ j ];
  const auto & c = f_c_open[ j ];
  const Index n = d.fun->get_num_active_var();
  if( n != Index( c.size() ) ) {
   same = false;
   break;
   }
  for( Index i = 0 ; i < n ; ++i )
   if( ( d.dq ? d.dq->get_linear_coefficient( i )
              : d.lin->get_coefficient( i ) ) != c[ i ] ) {
    same = false;
    break;
    }
  }

 f_c_open.clear();

 // the previous default channel first, so that what is shipped goes where
 // the Modification of the father went before; it may be no longer open if
 // it has been closed meanwhile, and then it is 0
 try {
  f_Block->set_default_channel( f_old_chnl );
  }
 catch( std::invalid_argument & ) {
  f_Block->set_default_channel( 0 );
  }
 f_old_chnl = 0;

 f_Block->close_channel( chnl , false , same );
 }

/*--------------------------------------------------------------------------*/

void FrankWolfeSolver::clear_active_set( void )
{
 for( auto & el : f_aset )
  delete el.f_sol;
 f_aset.clear();
 }

/*--------------------------------------------------------------------------*/

FrankWolfeSolver::Index FrankWolfeSolver::find_atom(
                  const std::vector< Function::FunctionValue > & val ) const
{
 // vertices coming from the (deterministic) LMO are bit-identical when equal;
 // a small relative tolerance absorbs any harmless numerical noise
 for( Index i = 0 ; i < f_aset.size() ; ++i ) {
  bool same = true;
  for( Index p = 0 ; p < val.size() ; ++p )
   if( std::abs( val[ p ] - f_aset[ i ].f_val[ p ] ) >
       1e-9 * ( 1 + std::abs( f_aset[ i ].f_val[ p ] ) ) ) {
    same = false;
    break;
    }
  if( same )
   return( i );
  }
 return( Index( f_aset.size() ) );
 }

/*--------------------------------------------------------------------------*/

void FrankWolfeSolver::bound_active_set( void )
{
 // keep the active set within intMaxAtoms by merging the least-active atoms
 // into a single aggregate atom (a convex combination that preserves x)

 if( ( f_max_atoms <= 0 ) ||
     ( Index( f_aset.size() ) <= Index( f_max_atoms ) ) )
  return;

 const Index G = Index( f_grad.size() );
 Index n_evict = Index( f_aset.size() ) - Index( f_max_atoms ) + 1;

 // pick the n_evict least-active atoms: smallest f_count, ties by smallest
 // f_weight
 std::vector< Index > idx( f_aset.size() );
 for( Index i = 0 ; i < idx.size() ; ++i )
  idx[ i ] = i;
 std::partial_sort( idx.begin() , idx.begin() + n_evict , idx.end() ,
   [ this ]( Index a , Index b ) {
    if( f_aset[ a ].f_count != f_aset[ b ].f_count )
     return( f_aset[ a ].f_count < f_aset[ b ].f_count );
    return( f_aset[ a ].f_weight < f_aset[ b ].f_weight ); } );

 // build the aggregate: a_bar = sum_{i in E} ( w_i / W ) atom_i , W = sum w_i
 double W = 0;
 for( Index k = 0 ; k < n_evict ; ++k )
  W += f_aset[ idx[ k ] ].f_weight;

 Atom agg;
 agg.f_weight = W;
 agg.f_count = 0;
 agg.f_val.assign( G , 0 );
 for( Index k = 0 ; k < n_evict ; ++k ) {
  Atom & e = f_aset[ idx[ k ] ];
  double w = ( W > 0 ? e.f_weight / W : 1.0 / n_evict );
  if( ! agg.f_sol )
   agg.f_sol = e.f_sol->scale( w );
  else
   agg.f_sol->sum( e.f_sol , w );
  for( Index p = 0 ; p < G ; ++p )
   agg.f_val[ p ] += w * e.f_val[ p ];
  agg.f_ci += w * e.f_ci;       // <c, .> is linear in the atom
  }

 // erase the evicted atoms (largest index first to keep indices valid),
 // deleting their Solution
 std::vector< Index > ev( idx.begin() , idx.begin() + n_evict );
 std::sort( ev.begin() , ev.end() , std::greater< Index >() );
 for( Index e : ev ) {
  delete f_aset[ e ].f_sol;
  f_aset.erase( f_aset.begin() + e );
  }

 f_aset.push_back( std::move( agg ) );
 }

/*--------------------------------------------------------------------------*/
/*--------------------------------- set_Block ------------------------------*/
/*--------------------------------------------------------------------------*/

void FrankWolfeSolver::set_Block( Block * block )
{
 if( block == f_Block )  // calling set_Block() twice on the same Block
  return;                // is explicitly allowed: do nothing

 if( f_Block )           // detaching from a previous Block
  cleanup();

 Solver::set_Block( block );  // this sets f_Block

 if( ! block )           // just detaching
  return;

 // the father Block must have no Variable and no Constraint of its own- - - -

 if( ( ! block->get_static_variable_groups().empty() ) ||
     ( ! block->get_dynamic_variable_groups().empty() ) )
  throw( std::invalid_argument(
   "FrankWolfeSolver: the father Block must have no Variable of its own" ) );

 if( ( ! block->get_static_constraint_groups().empty() ) ||
     ( ! block->get_dynamic_constraint_groups().empty() ) )
  throw( std::invalid_argument(
   "FrankWolfeSolver: the father Block must have no Constraint of its own" ) );

 // validate the father Objective and cache its (quadratic) structure, then
 // scan the sub-Block (validate, snapshot c0, build the scatter map). These
 // are factored out so they can be re-run by process_modifications() when a
 // Modification from the sub-Block invalidates the cached information.

 analyze_father();
 analyze_subBlocks();
 }

/*--------------------------------------------------------------------------*/

void FrankWolfeSolver::analyze_father( void )
{
 // the father Objective must be a FRealObjective with a C05Function- - - - -

 f_obj = dynamic_cast< FRealObjective * >( f_Block->get_objective() );
 if( ! f_obj )
  throw( std::invalid_argument(
   "FrankWolfeSolver: the father Block must have a FRealObjective" ) );

 f_fun = dynamic_cast< C05Function * >( f_obj->get_function() );
 if( ! f_fun )
  throw( std::invalid_argument(
   "FrankWolfeSolver: the father Objective Function must be a C05Function" ) );

 f_max = ( f_obj->get_sense() == Objective::eMax );

 // the exact line search is available when the father Objective is quadratic
 // (DQuadFunction or QuadFunction): cache its (static) quadratic structure,
 // i.e. the diagonal a_p and, for a QuadFunction, the off-diagonal terms

 f_dq_father = dynamic_cast< DQuadFunction * >( f_fun );  // DQuad or Quad
 f_quad_father = dynamic_cast< QuadFunction * >( f_fun ); // Quad only

 f_father_diag.clear();
 f_father_offdiag.clear();

 if( f_dq_father ) {
  Index G = f_fun->get_num_active_var();
  f_father_diag.resize( G );
  for( Index p = 0 ; p < G ; ++p )
   f_father_diag[ p ] = f_dq_father->get_quadratic_coefficient( p );

  if( f_quad_father ) {
   auto mat = f_quad_father->get_matrix();   // off-diagonal (lower half)
   for( int k = 0 ; k < mat.outerSize() ; ++k )
    for( QuadFunction::Qmat::InnerIterator it( mat , k ) ; it ; ++it )
     if( it.row() != it.col() )
      f_father_offdiag.emplace_back( Index( it.row() ) , Index( it.col() ) ,
                                     it.value() );
   }
  }

 // the strong convexity of the father, which is what dblFWt is measured
 // against: for a quadratic objective it is the smallest eigenvalue of the
 // Hessian, and Gershgorin bounds that from below by the smallest row of the
 // diagonal minus the sum of the absolute values of what is off it, which is
 // exact when there is nothing off it, i.e. for a DQuadFunction. It may well
 // be 0, the objective being convex and not strongly so, and then there is
 // nothing to take: whoever asked for it is left with the gradient
 f_t_auto = 0;
 if( ! f_father_diag.empty() ) {
  std::vector< OFValue > row( f_father_diag.size() , 0 );
  for( const auto & [ r , c , q ] : f_father_offdiag ) {
   row[ r ] += std::abs( q );
   row[ c ] += std::abs( q );
   }
  f_t_auto = Inf< OFValue >();
  for( Index p = 0 ; p < Index( f_father_diag.size() ) ; ++p )
   f_t_auto = std::min( f_t_auto , OFValue( f_father_diag[ p ] ) - row[ p ] );
  if( f_t_auto < 0 )
   f_t_auto = 0;
  }
 }

/*--------------------------------------------------------------------------*/

void FrankWolfeSolver::analyze_subBlocks( void )
{
 // there must be at least one sub-Block - - - - - - - - - - - - - - - - - - -

 const auto & sb = f_Block->get_nested_Blocks();
 f_nsb = Index( sb.size() );
 if( ! f_nsb )
  throw( std::invalid_argument(
   "FrankWolfeSolver: the father Block has no sub-Block" ) );

 // scan the sub-Block: validate the objectives and record the position each
 // of their variables has in them - - - - - - - - - - - - - - - - - - - - - -

 // what was added to which sub-Block Objective survives a re-analysis: the
 // Variable are still there, hence they are found among the active ones
 // below, but this Solver has to keep knowing that they are its own and that
 // it has to take them back out when it detaches
 std::unordered_map< const Block * , std::vector< Variable * > > was_added;
 for( auto & d : v_sb )
  if( ! d.added.empty() )
   was_added[ d.block ] = std::move( d.added );

 v_sb.clear();
 v_sb.resize( f_nsb );
 std::unordered_map< Variable * , std::pair< Index , Index > > var2pos;
 std::unordered_map< const Block * , Index > blk2sb;

 for( Index j = 0 ; j < f_nsb ; ++j ) {
  auto & d = v_sb[ j ];
  d.block = sb[ j ];
  blk2sb[ d.block ] = j;

  if( auto it = was_added.find( d.block ) ; it != was_added.end() )
   d.added = std::move( it->second );

  d.obj = dynamic_cast< FRealObjective * >( d.block->get_objective() );
  d.w = d.block->get_objective_weight();
  if( ! d.obj )
   throw( std::invalid_argument(
    "FrankWolfeSolver: a sub-Block has no FRealObjective" ) );

  d.fun = d.obj->get_function();
  d.dq  = dynamic_cast< DQuadFunction * >( d.fun );   // covers DQuad and Quad
  d.lin = d.dq ? nullptr : dynamic_cast< LinearFunction * >( d.fun );
  if( ( ! d.dq ) && ( ! d.lin ) )
   throw( std::invalid_argument( "FrankWolfeSolver: a sub-Block Objective "
    "Function is not a Linear/DQuad/QuadFunction" ) );

  if( ( d.obj->get_sense() == Objective::eMax ) != f_max )
   throw( std::invalid_argument( "FrankWolfeSolver: a sub-Block Objective "
    "sense differs from the father one" ) );

  Index n = d.fun->get_num_active_var();
  for( Index i = 0 ; i < n ; ++i )
   var2pos[ d.fun->get_active_var( i ) ] = { j , i };
  }

 // the father-Objective Variable that no sub-Block Objective prices - - - - -
 //
 // Such a Variable belongs to a sub-Block all the same, the Block it is of
 // saying which one, and it is the Oracle of that sub-Block that has to price
 // it: it is therefore added to the Objective of that sub-Block with a zero
 // coefficient, which leaves the problem the Oracle solves unchanged while
 // giving this Solver somewhere to scatter the gradient. The addition is
 // undone when this Solver detaches [see cleanup()]. A Variable of no
 // sub-Block, on the other hand, is one the decomposition cannot move, and
 // there is nothing to be done with it.

 Index G = f_fun->get_num_active_var();

 for( Index p = 0 ; p < G ; ++p ) {
  auto var = f_fun->get_active_var( p );
  if( var2pos.count( var ) )
   continue;

  // the sub-Block the Variable is of, i.e. the Block of it, or whichever of
  // its ancestors is a son of the father
  Index j = Inf< Index >();
  for( auto b = var->get_Block() ; b ; b = b->get_f_Block() )
   if( auto it = blk2sb.find( b ) ; it != blk2sb.end() ) {
    j = it->second;
    break;
    }

  if( j == Inf< Index >() )
   throw( std::invalid_argument( "FrankWolfeSolver: a father-Objective "
    "Variable is of no sub-Block" ) );

  auto & d = v_sb[ j ];
  auto cvar = dynamic_cast< ColVariable * >( var );
  if( ! cvar )
   throw( std::invalid_argument( "FrankWolfeSolver: a father-Objective "
    "Variable is not a ColVariable" ) );

  const Index i = d.fun->get_num_active_var();
  if( d.dq )
   d.dq->add_variable( cvar , 0 , 0 );
  else
   d.lin->add_variable( cvar , 0 );

  d.added.push_back( var );
  var2pos[ var ] = { j , i };
  }

 // snapshot the original linear coefficients, the ones just added comprised,
 // and build the gradient-to-sub-Block scatter map - - - - - - - - - - - - -

 for( Index j = 0 ; j < f_nsb ; ++j ) {
  auto & d = v_sb[ j ];
  Index n = d.fun->get_num_active_var();
  d.c0.resize( n );
  for( Index i = 0 ; i < n ; ++i )
   d.c0[ i ] = d.dq ? d.dq->get_linear_coefficient( i )
                    : d.lin->get_coefficient( i );
  }

 f_grad.resize( G );

 for( Index p = 0 ; p < G ; ++p ) {
  auto & pos = var2pos[ f_fun->get_active_var( p ) ];
  auto & d = v_sb[ pos.first ];
  d.grad_idx.push_back( p );
  d.obj_idx.push_back( pos.second );
  }

 f_xval.resize( G );
 f_vval.resize( G );
 }

/*--------------------------------------------------------------------------*/

void FrankWolfeSolver::snapshot_c0( void )
{
 // re-read the original linear coefficients c0 of every sub-Block Objective,
 // assuming the variable structure (hence the scatter map) is unchanged: used
 // by the fine handling of a sub-Block-Objective Modification
 for( auto & d : v_sb ) {
  Index n = d.fun->get_num_active_var();
  d.c0.resize( n );
  for( Index i = 0 ; i < n ; ++i )
   d.c0[ i ] = d.dq ? d.dq->get_linear_coefficient( i )
                    : d.lin->get_coefficient( i );
  }
 }

/*--------------------------------------------------------------------------*/
/*------------------------- PARAMETER HANDLING -----------------------------*/
/*--------------------------------------------------------------------------*/

void FrankWolfeSolver::set_par( idx_type par , int value )
{
 switch( par ) {
  case( intLMOObj ):     f_lmo_obj = value;     return;
  case( intLineSearch ): f_line_search = value; return;
  case( intLMOSlvr ):    f_lmo_slvr = value;    return;
  case( intAlgorithm ):  f_algorithm = value;   return;
  case( intMaxAtoms ):   f_max_atoms = value;   return;
  case( intCvxComb ):    f_cvx_comb = value;    return;
  case( intHandleMod ):  f_handle_mod = value;  return;
  case( intFWDirection ):
   if( ( value < eDirGradient ) || ( value > eDirPrimalDual ) )
    throw( std::invalid_argument( "FrankWolfeSolver::set_par: intFWDirection "
                                  "must be between 0 and 4" ) );
   f_direction = value;
   return;
  case( intFWBundleSize ):
   if( value < 2 )
    throw( std::invalid_argument( "FrankWolfeSolver::set_par: intFWBundleSize "
                                  "must be at least 2" ) );
   f_bundle_size = value;
   return;
  case( intInitPoint ):
   if( ( value != eInitLMO ) && ( value != eInitBlock ) )
    throw( std::invalid_argument( "FrankWolfeSolver::set_par: intInitPoint "
                                  "must be 0 or 1" ) );
   f_init_point = value;
   return;
  case( intFWOnReject ):
   if( ( value < eRejGradient ) || ( value > eRejStay ) )
    throw( std::invalid_argument( "FrankWolfeSolver::set_par: intFWOnReject "
                                  "must be 0, 1 or 2" ) );
   f_on_reject = value;
   return;
  case( intFWBestLB ):
   if( ( value != 0 ) && ( value != 1 ) )
    throw( std::invalid_argument( "FrankWolfeSolver::set_par: intFWBestLB "
                                  "must be 0 or 1" ) );
   f_use_best = value;
   return;
  case( intFWCutPolicy ):
   if( ( value != eCutOldest ) && ( value != eCutRelevant ) )
    throw( std::invalid_argument( "FrankWolfeSolver::set_par: intFWCutPolicy "
                                  "must be 0 or 1" ) );
   f_cut_policy = value;
   return;
  case( intFWCutPool ):
   if( value < 0 )
    throw( std::invalid_argument( "FrankWolfeSolver::set_par: intFWCutPool "
                                  "must not be negative" ) );
   f_cut_pool = value;
   return;
  case( intFWCutActive ): f_cut_active = value; return;
  case( intMaxThread ):  f_max_thread = value;  return;
  case( intMaxIter ):    f_max_iter = value;    return;
  case( intLogVerb ):    f_log_verb = value;    return;
  case( intEverykIt ):   f_everyk = value;      return;
  default:               CDASolver::set_par( par , value );
  }
 }

/*--------------------------------------------------------------------------*/

void FrankWolfeSolver::set_par( idx_type par , double value )
{
 switch( par ) {
  case( dblMaxTime ):  f_max_time = value; return;
  case( dblRelAcc ):   f_rel_acc = value;  return;
  case( dblAbsAcc ):   f_abs_acc = value;  return;
  case( dblEveryTTm ): f_every_t = value; return;
  case( dblFWt ):
   // a negative value is not a weight but the request to take one from the
   // problem, i.e. from the strong convexity of the father [see dblFWt]
   f_t = value;
   return;
  case( dblFWStep ):
   if( ! ( ( value > 0 ) && ( value <= 1 ) ) )
    throw( std::invalid_argument( "FrankWolfeSolver::set_par: dblFWStep "
                                  "must be in ( 0 , 1 ]" ) );
   f_step = value;
   return;
  case( dblFWAccept ):
   if( ! ( ( value >= 0 ) && ( value < 1 ) ) )
    throw( std::invalid_argument( "FrankWolfeSolver::set_par: dblFWAccept "
                                  "must be in [ 0 , 1 )" ) );
   f_accept = value;
   return;
  default:             CDASolver::set_par( par , value );
  }
 }

/*--------------------------------------------------------------------------*/

int FrankWolfeSolver::get_dflt_int_par( idx_type par ) const
{
 switch( par ) {
  case( intLMOObj ):     return( LMOLinear );
  case( intLineSearch ): return( LSAuto );
  case( intLMOSlvr ):    return( 0 );
  case( intAlgorithm ):  return( AlgVanilla );
  case( intMaxAtoms ):   return( 0 );
  case( intCvxComb ):    return( eObjCvxComb );
  case( intHandleMod ):  return( eModReset );
  case( intFWDirection ): return( eDirGradient );
  case( intFWBundleSize ): return( 10 );
  case( intInitPoint ):  return( eInitLMO );
  case( intFWOnReject ): return( eRejGradient );
  case( intFWBestLB ):   return( 0 );
  case( intFWCutPolicy ): return( eCutOldest );
  case( intFWCutPool ):  return( 0 );
  case( intFWCutActive ): return( -1 );
  default:               return( CDASolver::get_dflt_int_par( par ) );
  }
 }

/*--------------------------------------------------------------------------*/

int FrankWolfeSolver::get_int_par( idx_type par ) const
{
 switch( par ) {
  case( intLMOObj ):     return( f_lmo_obj );
  case( intLineSearch ): return( f_line_search );
  case( intLMOSlvr ):    return( f_lmo_slvr );
  case( intAlgorithm ):  return( f_algorithm );
  case( intMaxAtoms ):   return( f_max_atoms );
  case( intCvxComb ):    return( f_cvx_comb );
  case( intHandleMod ):  return( f_handle_mod );
  case( intFWDirection ): return( f_direction );
  case( intFWBundleSize ): return( f_bundle_size );
  case( intInitPoint ):  return( f_init_point );
  case( intFWOnReject ): return( f_on_reject );
  case( intFWBestLB ):   return( f_use_best );
  case( intFWCutPolicy ): return( f_cut_policy );
  case( intFWCutPool ):  return( f_cut_pool );
  case( intFWCutActive ): return( f_cut_active );
  case( intMaxThread ):  return( f_max_thread );
  case( intMaxIter ):    return( f_max_iter );
  case( intLogVerb ):    return( f_log_verb );
  case( intEverykIt ):   return( f_everyk );
  default:               return( CDASolver::get_int_par( par ) );
  }
 }

/*--------------------------------------------------------------------------*/

double FrankWolfeSolver::get_dbl_par( idx_type par ) const
{
 switch( par ) {
  case( dblMaxTime ):  return( f_max_time );
  case( dblRelAcc ):   return( f_rel_acc );
  case( dblAbsAcc ):   return( f_abs_acc );
  case( dblEveryTTm ): return( f_every_t );
  case( dblFWt ):      return( f_t );
  case( dblFWStep ):   return( f_step );
  case( dblFWAccept ): return( f_accept );
  default:             return( CDASolver::get_dbl_par( par ) );
  }
 }

/*--------------------------------------------------------------------------*/

void FrankWolfeSolver::set_par( idx_type par , std::string && value )
{
 if( par == strFWMPBCfg ) {
  f_mpb_cfg = std::move( value );
  return;
  }

 CDASolver::set_par( par , std::move( value ) );
 }

/*--------------------------------------------------------------------------*/

const std::string & FrankWolfeSolver::get_str_par( idx_type par ) const
{
 if( par == strFWMPBCfg )
  return( f_mpb_cfg );

 return( CDASolver::get_str_par( par ) );
 }

/*--------------------------------------------------------------------------*/

Solver::idx_type FrankWolfeSolver::str_par_str2idx( const std::string & name )
 const
{
 for( idx_type i = 0 ; i < FWSlv_str_pars_str.size() ; ++i )
  if( name == FWSlv_str_pars_str[ i ] )
   return( strLastParCDAS + i );

 return( CDASolver::str_par_str2idx( name ) );
 }

/*--------------------------------------------------------------------------*/

const std::string & FrankWolfeSolver::str_par_idx2str( idx_type idx ) const
{
 if( ( idx >= strLastParCDAS ) && ( idx < strLastParFWSlv ) )
  return( FWSlv_str_pars_str[ idx - strLastParCDAS ] );

 return( CDASolver::str_par_idx2str( idx ) );
 }

/*--------------------------------------------------------------------------*/

double FrankWolfeSolver::get_dflt_dbl_par( idx_type par ) const
{
 if( par == dblFWt )
  return( 1 );
 if( par == dblFWStep )
  return( 0.75 );
 if( par == dblFWAccept )
  return( 0 );

 return( CDASolver::get_dflt_dbl_par( par ) );
 }

/*--------------------------------------------------------------------------*/

Solver::idx_type FrankWolfeSolver::dbl_par_str2idx( const std::string & name )
 const
{
 for( idx_type i = 0 ; i < FWSlv_dbl_pars_str.size() ; ++i )
  if( name == FWSlv_dbl_pars_str[ i ] )
   return( dblLastParCDAS + i );

 return( CDASolver::dbl_par_str2idx( name ) );
 }

/*--------------------------------------------------------------------------*/

const std::string & FrankWolfeSolver::dbl_par_idx2str( idx_type idx ) const
{
 if( ( idx >= dblLastParCDAS ) && ( idx < dblLastParFWSlv ) )
  return( FWSlv_dbl_pars_str[ idx - dblLastParCDAS ] );

 return( CDASolver::dbl_par_idx2str( idx ) );
 }

/*--------------------------------------------------------------------------*/

Solver::idx_type FrankWolfeSolver::int_par_str2idx( const std::string & name )
 const
{
 for( idx_type i = 0 ; i < FWSlv_int_pars_str.size() ; ++i )
  if( name == FWSlv_int_pars_str[ i ] )
   return( intLastParCDAS + i );

 return( CDASolver::int_par_str2idx( name ) );
 }

/*--------------------------------------------------------------------------*/

const std::string & FrankWolfeSolver::int_par_idx2str( idx_type idx ) const
{
 if( ( idx >= intLastParCDAS ) && ( idx < intLastParFWSlv ) )
  return( FWSlv_int_pars_str[ idx - intLastParCDAS ] );

 return( CDASolver::int_par_idx2str( idx ) );
 }

/*--------------------------------------------------------------------------*/
/*------------------------ SOLVING THE PROBLEM -----------------------------*/
/*--------------------------------------------------------------------------*/

void FrankWolfeSolver::acquire_LMOs( void )
{
 for( Index j = 0 ; j < f_nsb ; ++j ) {
  auto & d = v_sb[ j ];
  const auto & rs = d.block->get_registered_solvers();
  if( int( rs.size() ) <= f_lmo_slvr )
   throw( std::logic_error( "FrankWolfeSolver: sub-Block " +
    std::to_string( j ) + " has no :Solver at index " +
    std::to_string( f_lmo_slvr ) + " to use as LMO" ) );
  auto it = rs.begin();
  std::advance( it , f_lmo_slvr );
  d.lmo = *it;

  // lend FrankWolfeSolver's identity to the LMO :Solver, so that it can
  // lock its sub-Block (which is owned by f_id via the father Block lock)
  d.lmo->set_id( f_id );
  }
 }

/*--------------------------------------------------------------------------*/

void FrankWolfeSolver::evaluate_gradient( void )
{
 // evaluate the father Objective at the current point and extract its
 // diagonal linearization (the gradient); the father is assumed never to
 // produce vertical linearizations

 f_fun->compute( true );
 if( ! f_fun->has_linearization( true ) )
  f_fun->compute_new_linearization( true );
 f_fun->get_linearization_coefficients( f_grad.data() );
 }

/*--------------------------------------------------------------------------*/

void FrankWolfeSolver::build_master( void )
{
 /* One component, the linking function, whose bundle is the pairs the method
  * produces; the stabilization is the proximal one, which is the master the
  * formulae of the file documentation are written for. The master works in
  * the space of the "active" Variable of the linking function, which is the
  * space the gradients live in. */

 if( f_mpb_cfg.empty() )
  throw( std::logic_error( "FrankWolfeSolver: the direction of eDirBundleMP "
                           "comes from a master problem, which needs the "
                           "BlockSolverConfig of a Solver [strFWMPBCfg]" ) );

 f_mpb = new MasterProblemBlock();

 f_mpb->configure( true ,                        // the primal form
                   std::max( f_bundle_size , 2 ) ,
                   int( f_grad.size() ) ,
                   1 ,                           // one hard component
                   std::vector< C05Function * >() ,
                   {} ,
                   MasterProblemBlock::kProximal ,
                   ! f_max );

 // no bound on the displacement: the direction is taken for its own sake,
 // the step being what the line search of the method decides
 const auto INF = Inf< double >();
 f_mpb->set_box( std::vector< double >( f_grad.size() , - INF ) ,
                 std::vector< double >( f_grad.size() , INF ) );

 f_mpb->register_Solver( std::string( f_mpb_cfg ) );
 }

/*--------------------------------------------------------------------------*/

void FrankWolfeSolver::drop_master( void )
{
 /* The pieces of the master are linearizations of the linking function as
  * it was when they were taken, which a Modification may have changed since:
  * they go with the compute() they were taken in, as those of eDirBundle and
  * eDirAggregate do, and the master is built again at the next one. */

 if( f_mpb ) {
  f_mpb->unregister_Solvers();
  delete f_mpb;
  f_mpb = nullptr;
  }
 f_next_slot = 0;
 f_pool.clear();
 f_slot_used.clear();
 f_cut_count = 0;
 }

/*--------------------------------------------------------------------------*/

void FrankWolfeSolver::relevant_cuts( OFValue fx , std::vector< double > && g ,
                                      double c )
{
 const int m = std::max( f_bundle_size , 2 );
 const Index pool = Index( std::max( f_cut_pool , m ) );
 const int mact = ( f_cut_active < 0 ) ? ( m - 1 ) / 2
                                       : std::min( f_cut_active , m - 1 );

 // below this a weight of the master is round-off, not an active piece
 constexpr double theta_min = 1e-9;

 if( f_slot_used.size() != Index( m ) )
  f_slot_used.assign( m , false );

 auto drop = [ & ]( PoolCut & pc ) {
  if( pc.slot >= 0 ) {
   f_mpb->remove_cut( 0 , pc.slot );
   f_slot_used[ pc.slot ] = false;
   pc.slot = -1;
   }
  };

 // the current piece enters the pool, and its last place is the current one
 PoolCut cur;
 cur.g = std::move( g );
 cur.c = c;
 cur.born = f_cut_count++;
 f_pool.push_back( std::move( cur ) );

 // the pool is pruned: what goes is neither the current piece nor an active
 // one, and it has been given to the master the fewest times; if all of
 // them are active, the one with the smallest weight goes
 while( f_pool.size() > pool ) {
  const Index last = f_pool.size() - 1;
  Index out = last;
  for( Index i = 0 ; i < last ; ++i ) {
   if( f_pool[ i ].theta > theta_min )
    continue;
   if( ( out == last ) || ( f_pool[ i ].n_sel < f_pool[ out ].n_sel ) ||
       ( ( f_pool[ i ].n_sel == f_pool[ out ].n_sel ) &&
         ( f_pool[ i ].born < f_pool[ out ].born ) ) )
    out = i;
   }
  if( out == last )
   for( Index i = 0 ; i < last ; ++i )
    if( ( out == last ) || ( f_pool[ i ].theta < f_pool[ out ].theta ) )
     out = i;
  drop( f_pool[ out ] );
  f_pool.erase( f_pool.begin() + out );
  }

 const Index last = f_pool.size() - 1;
 const Index G = Index( f_xval.size() );

 // the linearization error of each piece at the current iterate
 std::vector< double > sigma( f_pool.size() , 0 );
 for( Index i = 0 ; i < last ; ++i ) {
  double s = double( fx ) - f_pool[ i ].c;
  for( Index p = 0 ; p < G ; ++p )
   s -= f_pool[ i ].g[ p ] * f_xval[ p ];
  sigma[ i ] = s;
  }

 // the selection: the current piece, the active ones with the largest
 // weights, then the others with the smallest errors while there is room
 std::vector< bool > in( f_pool.size() , false );
 in[ last ] = true;
 std::vector< Index > ord;
 for( Index i = 0 ; i < last ; ++i )
  if( f_pool[ i ].theta > theta_min )
   ord.push_back( i );
 std::sort( ord.begin() , ord.end() , [ & ]( Index a , Index b ) {
  return( f_pool[ a ].theta > f_pool[ b ].theta ); } );
 int room = m - 1;
 for( Index k = 0 ; ( k < ord.size() ) && ( int( k ) < mact ) ; ++k ) {
  in[ ord[ k ] ] = true;
  --room;
  }
 ord.clear();
 for( Index i = 0 ; i < last ; ++i )
  if( ! in[ i ] )
   ord.push_back( i );
 std::sort( ord.begin() , ord.end() , [ & ]( Index a , Index b ) {
  return( sigma[ a ] < sigma[ b ] ); } );
 for( Index k = 0 ; ( k < ord.size() ) && ( room > 0 ) ; ++k , --room )
  in[ ord[ k ] ] = true;

 // what is not selected leaves the master, then what is selected and not
 // there enters it, in the slots that have been freed
 for( Index i = 0 ; i < f_pool.size() ; ++i )
  if( ! in[ i ] )
   drop( f_pool[ i ] );
 for( Index i = 0 ; i < f_pool.size() ; ++i ) {
  if( ! in[ i ] )
   continue;
  ++f_pool[ i ].n_sel;
  if( f_pool[ i ].slot >= 0 )
   continue;
  int slot = 0;
  while( f_slot_used[ slot ] )
   ++slot;
  f_slot_used[ slot ] = true;
  f_pool[ i ].slot = slot;
  std::vector< double > gi( f_pool[ i ].g );
  f_mpb->add_cut( 0 , slot , std::move( gi ) , f_pool[ i ].c );
  }
 }

/*--------------------------------------------------------------------------*/

void FrankWolfeSolver::master_direction( OFValue fx )
{
 if( ! f_mpb )
  build_master();

 const Index G = Index( f_grad.size() );

 /* The current iterate is the stability centre, and every linearization is
  * read against it: the master keeps the constants as they are and rebuilds
  * the errors itself at every reference it is given, which is the property
  * that makes carrying the older pieces forward free. */

 f_mpb->set_reference( f_xval , std::vector< double >( 1 , double( fx ) ) );

 // the gradient at the current iterate, whose constant is the value of the
 // function there, i.e. an error of 0 at the centre
 std::vector< double > g( f_grad.begin() , f_grad.end() );
 double alpha = double( fx );
 for( Index p = 0 ; p < G ; ++p )
  alpha -= g[ p ] * f_xval[ p ];

 if( f_cut_policy == eCutRelevant )
  relevant_cuts( fx , std::move( g ) , alpha );
 else {
  if( f_mpb->add_cut( 0 , std::move( g ) , alpha ) < 0 ) {
   // the bundle is full: the oldest piece makes room for the new one
   f_mpb->remove_cut( 0 , f_next_slot );
   std::vector< double > gg( f_grad.begin() , f_grad.end() );
   f_mpb->add_cut( 0 , f_next_slot , std::move( gg ) , alpha );
   }
  f_next_slot = ( f_next_slot + 1 ) % std::max( f_bundle_size , 2 );
  }

 f_mpb->set_t( stab_weight() );

 if( f_mpb->solve_master() < Solver::kOK ) {
  p_dir = & f_grad;                     // the master says nothing: the
  f_sigma = 0;                          // gradient is always a fallback
  for( auto & pc : f_pool )
   pc.theta = 0;
  return;
  }

 // the weights of the pieces, which the next selection starts from, and
 // how many of them are positive
 for( auto & pc : f_pool )
  pc.theta = ( pc.slot >= 0 ) ? f_mpb->get_theta( 0 , pc.slot ) : 0;
 f_n_support = 0;
 for( double th : f_mpb->get_thetas( 0 ) )
  if( th > 1e-9 )
   ++f_n_support;

 const auto z = f_mpb->get_aggregated_subgradient( 0 );
 if( z.size() < G ) {
  p_dir = & f_grad;
  f_sigma = 0;
  return;
  }

 f_bdir.resize( G );
 for( Index p = 0 ; p < G ; ++p )
  f_bdir[ p ] = z[ p ];
 p_dir = & f_bdir;

 // the aggregate linearization error of the direction at the current
 // iterate, i.e. the sigma* that makes z* a sigma*-subgradient there: it is
 // what the bound has to be weakened by [see compute_vanilla()]
 f_sigma = f_mpb->get_aggregated_alpha( 0 );
 if( f_sigma < 0 )
  f_sigma = 0;
 }

/*--------------------------------------------------------------------------*/

void FrankWolfeSolver::bundle_direction( OFValue fx )
{
 // the direction is the gradient unless one is built below, and the gradient
 // is a subgradient with no error at all
 f_sigma = 0;
 f_n_support = 1;

 if( f_direction == eDirBundleMP ) {
  master_direction( fx );
  f_pgrad = f_grad;
  f_pxval = f_xval;
  f_pval = fx;
  return;
  }

 if( f_direction == eDirAggregate ) {
  aggregate_direction( fx );
  return;
  }

 if( f_direction == eDirPrimalDual ) {
  primal_dual_direction( fx );
  return;
  }

 if( f_direction != eDirBundle ) {
  p_dir = & f_grad;
  return;
  }

 const Index G = Index( f_grad.size() );

 /* The master problem of the two pieces (g, 0) at the current iterate and
  * (gp, alpha) at the previous one is, in its dual form,
  *
  *   min { alpha theta + ( t / 2 ) || g + theta ( gp - g ) ||^2 :
  *         theta in [ 0 , 1 ] }
  *
  * whose solution is written down at once. With theta = 0 the direction is
  * the gradient, i.e. the by-the-book method, which is what a t of 0, a
  * first iteration or two gradients that agree give. */

 const OFValue t = stab_weight();

 if( ( ! f_pgrad.empty() ) && ( t > 0 ) ) {
  // the linearization error of the previous gradient at the current iterate,
  // which convexity makes non-negative: what is below 0 is numerical noise
  OFValue alpha = fx - f_pval;
  for( Index p = 0 ; p < G ; ++p )
   alpha -= f_pgrad[ p ] * ( f_xval[ p ] - f_pxval[ p ] );
  if( alpha < 0 )
   alpha = 0;

  OFValue gd = 0 , dd = 0;
  for( Index p = 0 ; p < G ; ++p ) {
   const auto di = f_pgrad[ p ] - f_grad[ p ];
   gd += f_grad[ p ] * di;
   dd += di * di;
   }

  OFValue theta = 0;
  if( dd > 0 ) {
   theta = - ( t * gd + alpha ) / ( t * dd );
   if( theta < 0 )
    theta = 0;
   else
    if( theta > 1 )
     theta = 1;
   }

  if( theta > 0 ) {
   f_bdir.resize( G );
   for( Index p = 0 ; p < G ; ++p )
    f_bdir[ p ] = f_grad[ p ] + theta * ( f_pgrad[ p ] - f_grad[ p ] );
   p_dir = & f_bdir;
   f_n_support = ( theta < 1 ) ? 2 : 1;

   // the direction is the combination of a linearization with error 0, the
   // gradient here, and one with error alpha, so it is a sigma*-subgradient
   // with sigma* = theta alpha [see compute_vanilla()]
   f_sigma = theta * alpha;
   }
  else
   p_dir = & f_grad;
  }
 else
  p_dir = & f_grad;

 // whatever the direction, what is recorded for the next iteration is the
 // gradient as it is, together with the point it was taken at and the value
 // of the function there
 f_pgrad = f_grad;
 f_pxval = f_xval;
 f_pval = fx;
 }

/*--------------------------------------------------------------------------*/

void FrankWolfeSolver::aggregate_direction( OFValue fx )
{
 const Index G = Index( f_grad.size() );

 /* The two pieces are the gradient g at the current iterate x, whose error
  * there is 0, and the aggregate a with constant b, whose error at x is
  * sigma = f( x ) - b - < a , x >, non-negative since the aggregate is a
  * combination of linearizations of the convex linking function. The master
  * problem is, in its dual form,
  *
  *   min { lambda sigma + ( t / 2 ) || g + lambda ( a - g ) ||^2 :
  *         lambda in [ 0 , 1 ] }
  *
  * whose solution is written down at once, and the aggregate of the next
  * iteration is the combination it chooses, whatever happens to the
  * direction afterwards. */

 // the constant of the piece of the gradient at x: f( x ) - < g , x >
 OFValue bc = fx;
 for( Index p = 0 ; p < G ; ++p )
  bc -= f_grad[ p ] * f_xval[ p ];

 const OFValue t = stab_weight();
 OFValue lambda = 0;

 if( ( f_agg.size() == G ) && ( t > 0 ) ) {
  // what is below 0 is numerical noise
  OFValue sigma = fx - f_agg_b;
  for( Index p = 0 ; p < G ; ++p )
   sigma -= f_agg[ p ] * f_xval[ p ];
  if( sigma < 0 )
   sigma = 0;

  OFValue gd = 0 , dd = 0;
  for( Index p = 0 ; p < G ; ++p ) {
   const auto di = f_agg[ p ] - f_grad[ p ];
   gd += f_grad[ p ] * di;
   dd += di * di;
   }

  if( dd > 0 )
   lambda = std::min( OFValue( 1 ) ,
                      std::max( OFValue( 0 ) , - ( sigma + t * gd ) /
                                               ( t * dd ) ) );

  if( lambda > 0 ) {
   f_bdir.resize( G );
   for( Index p = 0 ; p < G ; ++p )
    f_bdir[ p ] = f_grad[ p ] + lambda * ( f_agg[ p ] - f_grad[ p ] );
   p_dir = & f_bdir;
   f_sigma = lambda * sigma;
   f_n_support = ( lambda < 1 ) ? 2 : 1;
   }
  else
   p_dir = & f_grad;

  for( Index p = 0 ; p < G ; ++p )
   f_agg[ p ] = f_grad[ p ] + lambda * ( f_agg[ p ] - f_grad[ p ] );
  f_agg_b = bc + lambda * ( f_agg_b - bc );
  }
 else {
  // no aggregate yet, or no stabilization: the direction is the gradient,
  // and the aggregate starts from its piece
  p_dir = & f_grad;
  f_agg.assign( f_grad.begin() , f_grad.end() );
  f_agg_b = bc;
  }
 }

/*--------------------------------------------------------------------------*/

void FrankWolfeSolver::primal_dual_direction( OFValue fx )
{
 const Index G = Index( f_grad.size() );

 /* The two pieces are those of aggregate_direction(), the gradient g at the
  * current iterate x with error 0 and the aggregate a with error sigma, and
  * mu is the weight of g. With w the vertex the oracle has given for a, the
  * gap the direction z = a + mu ( g - a ) gives is at most
  *
  *   ( 1 - mu ) sigma + < z , x - w > + sum_j || z_j - a_j ||^2 / ( 2 k_j )
  *
  * k_j = || a_j || / R_j being how fast < a_j , . > grows away from w_j on
  * the ball of radius R_j of the sub-Block j (or the same coordinate by
  * coordinate on a box), and z - a = mu ( g - a ): the minimum over mu in
  * [ 0 , 1 ] of this convex quadratic is written down at once, and with
  * mu = 0 the bound is the one a gave. */

 // the constant of the piece of the gradient at x: f( x ) - < g , x >
 OFValue bc = fx;
 for( Index p = 0 ; p < G ; ++p )
  bc -= f_grad[ p ] * f_xval[ p ];

 OFValue mu = 1;
 if( ( f_agg.size() == G ) && ( f_pd_w.size() == G ) ) {
  // what is below 0 is numerical noise
  OFValue sigma = fx - f_agg_b;
  for( Index p = 0 ; p < G ; ++p )
   sigma -= f_agg[ p ] * f_xval[ p ];
  if( sigma < 0 )
   sigma = 0;

  // the slope at mu = 0 of the linear part, and the curvature
  OFValue slope = - sigma;
  for( Index p = 0 ; p < G ; ++p )
   slope += ( f_grad[ p ] - f_agg[ p ] ) * ( f_xval[ p ] - f_pd_w[ p ] );

  /* With d_j = g_j - a_j, b_j = 2 || a_j + c_j || and D_j the diameter of
   * the feasible region of the sub-Block j (2 R_j for a ball, u_i - l_i for
   * a coordinate of a box, taken one by one), the growth of < a_j , . >
   * away from w_j gives, at distance s <= D_j,
   *
   *   < z_j - a_j , w_j - v_j > - < a_j , v_j - w_j >
   *     <= mu || d_j || s - ( b_j / ( 2 D_j ) ) s^2 ,
   *
   * whose maximum over s in [ 0 , D_j ] is the quadratic of the closed form
   * when mu || d_j || <= b_j and the linear mu || d_j || D_j - b_j D_j / 2
   * past it. Each term is convex in mu and stays finite as a_j + c_j goes
   * to 0, where it is just mu || d_j || D_j: the master is the minimum over
   * mu in [ 0 , 1 ] of the slope times mu plus their sum, whose derivative
   * is nondecreasing and piecewise linear with a kink at mu = b_j / || d_j ||
   * for each term. c is the cost of the sub-Block the oracle is given; on a
   * ball whose sub-Block has Variable the father does not see, the norm of
   * a + c is taken on those the father sees, which only makes b_j smaller */
  struct Term { OFValue kink , n , D , b; };
  std::vector< Term > terms;
  for( Index j = 0 ; j < f_nsb ; ++j ) {
   const bool ball = ( f_pd_radius[ j ] > 0 );
   OFValue na = 0 , nd = 0;
   for( auto p : v_sb[ j ].grad_idx ) {
    const auto di = f_grad[ p ] - f_agg[ p ];
    const auto ap = f_agg[ p ] + f_pd_cost[ p ];   // what the oracle sees
    if( ball ) {
     na += ap * ap;
     nd += di * di;
     }
    else
     if( ( di != 0 ) && ( f_pd_width[ p ] > 0 ) ) {
      const OFValue n = std::abs( di ) , b = 2 * std::abs( ap );
      terms.push_back( { b / n , n , f_pd_width[ p ] , b } );
      }
    }
   if( nd > 0 ) {
    const OFValue n = std::sqrt( nd ) , b = 2 * std::sqrt( na );
    terms.push_back( { b / n , n , 2 * f_pd_radius[ j ] , b } );
    }
   }

  // the derivative at mu is slope + sum_j n_j D_j over the terms already
  // linear (kink <= mu) + mu sum_j n_j^2 D_j / b_j over the others
  std::sort( terms.begin() , terms.end() ,
             []( const Term & l , const Term & r ) {
              return( l.kink < r.kink ); } );
  OFValue A = slope , B = 0;
  for( const auto & tm : terms )
   if( tm.b > 0 )
    B += tm.n * tm.n * tm.D / tm.b;
  mu = 1;
  OFValue lo = 0;
  for( std::size_t k = 0 ; ; ++k ) {
   const OFValue hi = ( k < terms.size() ) ?
                      std::min( terms[ k ].kink , OFValue( 1 ) ) : 1;
   if( hi > lo ) {
    if( A + B * lo >= 0 ) { mu = lo; break; }
    if( A + B * hi >= 0 ) { mu = - A / B; break; }
    }
   if( ( k >= terms.size() ) || ( terms[ k ].kink >= 1 ) )
    break;
   const auto & tm = terms[ k ];
   A += tm.n * tm.D;
   if( tm.b > 0 )
    B -= tm.n * tm.n * tm.D / tm.b;
   lo = std::max( lo , tm.kink );
   }
  if( ( mu > 0 ) && ( mu < 1 ) && ( A + B * mu < 0 ) )
   mu = 1;   // only rounding can get here
  if( mu < 0 )
   mu = 0;

  if( mu < 1 ) {
   f_bdir.resize( G );
   for( Index p = 0 ; p < G ; ++p )
    f_bdir[ p ] = f_agg[ p ] + mu * ( f_grad[ p ] - f_agg[ p ] );
   p_dir = & f_bdir;
   f_sigma = ( 1 - mu ) * sigma;
   f_n_support = ( mu > 0 ) ? 2 : 1;
   f_agg = f_bdir;
   f_agg_b = bc + ( 1 - mu ) * ( f_agg_b - bc );
   return;
   }
  }

 // no aggregate yet, or the master chose the gradient: the aggregate is its
 // piece
 p_dir = & f_grad;
 f_agg.assign( f_grad.begin() , f_grad.end() );
 f_agg_b = bc;
 }

/*--------------------------------------------------------------------------*/

void FrankWolfeSolver::analyze_sets( void )
{
 f_pd_radius.assign( f_nsb , 0 );
 f_pd_width.assign( f_fun->get_num_active_var() , 0 );
 f_pd_cost.assign( f_fun->get_num_active_var() , 0 );

 // the oracle minimizes a linear function, the direction plus the cost of
 // the sub-Block when intLMOObj puts it in, and that cost moves the vector
 // whose growth is bounded below by the same amount for all the pieces
 const bool alpha = ( f_lmo_obj == LMOFull );

 for( Index j = 0 ; j < f_nsb ; ++j ) {
  const auto & d = v_sb[ j ];
  bool ok = ( d.lin || ( d.dq && ( f_lmo_obj == LMOLinear ) ) ) &&
            d.block->get_nested_Blocks().empty();
  if( ok && alpha )
   for( Index k = 0 ; k < Index( d.obj_idx.size() ) ; ++k )
    f_pd_cost[ d.grad_idx[ k ] ] = d.c0[ d.obj_idx[ k ] ];

  // the ball q || x ||^2 + < l , x > + k <= r, whose centre is - l / 2 q and
  // whose radius is sqrt( ( r - k ) / q + || l ||^2 / 4 q^2 ), or the box
  // given by the bounds of all the Variable
  Index nballs = 0;
  OFValue R2 = 0;
  std::unordered_map< const Variable * , OFValue > width;
  const std::function< void( Constraint & ) > visit = [ & ]( Constraint & c ) {
   if( auto ov = dynamic_cast< OneVarConstraint * >( & c ) ) {
    const bool lo = ov->get_lhs() > - Inf< RowConstraint::RHSValue >();
    const bool up = ov->get_rhs() < Inf< RowConstraint::RHSValue >();
    if( lo && up )
     width[ ov->get_active_var( 0 ) ] = ov->get_rhs() - ov->get_lhs();
    else
     if( lo || up )
      ok = false;
    return;
    }
   auto fr = dynamic_cast< FRowConstraint * >( & c );
   auto dq = fr ? dynamic_cast< DQuadFunction * >( fr->get_function() )
                : nullptr;
   if( ( ! dq ) || dynamic_cast< QuadFunction * >( dq ) ||
       ( fr->get_lhs() > - Inf< RowConstraint::RHSValue >() ) ||
       ( fr->get_rhs() >= Inf< RowConstraint::RHSValue >() ) ||
       ( ! dq->get_num_active_var() ) ) {
    ok = false;
    return;
    }
   const OFValue q = dq->get_quadratic_coefficient( 0 );
   OFValue l2 = 0;
   for( Index i = 0 ; i < dq->get_num_active_var() ; ++i ) {
    if( ( ! ( q > 0 ) ) ||
        ( std::abs( dq->get_quadratic_coefficient( i ) - q ) > 1e-12 * q ) ) {
     ok = false;
     return;
     }
    l2 += dq->get_linear_coefficient( i ) * dq->get_linear_coefficient( i );
    }
   R2 = ( fr->get_rhs() - dq->get_constant_term() ) / q + l2 / ( 4 * q * q );
   ++nballs;
   };

  if( ok ) {
   for( const auto & g : d.block->get_static_constraint_groups() )
    g->for_each( visit );
   for( const auto & g : d.block->get_dynamic_constraint_groups() )
    g->for_each( visit );
   }

  if( ok && ( nballs == 1 ) && width.empty() && ( R2 > 0 ) ) {
   f_pd_radius[ j ] = std::sqrt( R2 );
   continue;
   }

  if( ok && ( ! nballs ) ) {
   for( auto p : d.grad_idx ) {
    auto it = width.find( f_fun->get_active_var( p ) );
    if( it == width.end() ) { ok = false; break; }
    f_pd_width[ p ] = it->second;
    }
   }
  else
   ok = false;

  if( ! ok )
   throw( std::invalid_argument( "FrankWolfeSolver::analyze_sets: "
           "intFWDirection eDirPrimalDual needs every sub-Block to be a "
           "Euclidean ball or a box, with an oracle of a linear function" ) );
  }
 }

/*--------------------------------------------------------------------------*/

bool FrankWolfeSolver::correct_direction( OFValue dec , OFValue cert )
{
 // only a direction that decreases the function can be corrected, and only
 // when intFWOnReject asks for it
 if( ( f_on_reject != eRejCorrect ) || ( ! ( dec > 0 ) ) ||
     ( ! ( cert > dec ) ) )
  return( false );

 /* With z the refused direction, U = cert the bound it gives and G = dec the
  * decrease the gradient g promises towards its vertex, 0 < G < eta U, the
  * direction ( 1 - lambda ) g + lambda z with the lambda below is an
  * approximate subgradient with error lambda sigma*, and the step towards
  * its vertex passes the test of dblFWAccept (Iommazzo, Rinaldi, Frangioni,
  * the certified correction): the current piece having error 0, the
  * combination gives a bound of at most ( 1 - lambda ) G+ + lambda U, G+ >= G
  * being the decrease towards the new vertex. */

 const OFValue lambda = ( 1 - f_accept ) * dec / ( f_accept * ( cert - dec ) );
 if( ! ( ( lambda > 0 ) && ( lambda < 1 ) ) )
  return( false );

 const Index G = Index( f_grad.size() );
 const auto & dir = *p_dir;
 std::vector< Function::FunctionValue > cdir( G );
 for( Index p = 0 ; p < G ; ++p )
  cdir[ p ] = f_grad[ p ] + lambda * ( dir[ p ] - f_grad[ p ] );
 f_bdir = std::move( cdir );
 p_dir = & f_bdir;
 f_sigma *= lambda;
 ++f_n_corrected;
 return( true );
 }

/*--------------------------------------------------------------------------*/

void FrankWolfeSolver::scatter( void )
{
 // write alpha * c_j + g_j into the linear coefficients of each sub-Block
 // Objective; the quadratic part (if any) is left untouched

 const bool alpha = ( f_lmo_obj == LMOFull );

 // the Modification of the previous scatter() are superseded by those
 // below, which touch the same coefficients: the channel of the father
 // keeps only the last ones [see compute()]
 if( f_chnl )
  f_Block->clear_channel( f_chnl );

 // set before the first change, so that restore_objectives() also undoes a
 // scatter() interrupted by an exception
 f_modified = true;

 // what the oracle is given is the gradient unless a direction has been
 // built out of more than it [see bundle_direction()]
 const auto & dir = p_dir ? *p_dir : f_grad;

 for( auto & d : v_sb ) {
  Index n = Index( d.c0.size() );

  // LMOFull with the father touching only a proper subset of the sub-Block
  // Objective variables: update *only* those coefficients (a Subset
  // Modification), leaving the father-irrelevant ones at their original value
  // c0. This is both cheaper and necessary when the sub-Block Objective
  // carries extra variables the father does not reach (e.g. formulation
  // auxiliaries): a full-range change would also rewrite those, and some Block
  // reject (or mis-map) a change to them when translating the abstract
  // Objective change into their physical data. The subset is passed sorted
  // (ordered = true), as required by such abstract-to-physical translators.
  if( alpha && ( d.obj_idx.size() < std::size_t( n ) ) ) {
   std::vector< std::pair< Index , FunctionValue > > upd( d.obj_idx.size() );
   for( Index k = 0 ; k < d.obj_idx.size() ; ++k )
    upd[ k ] = { d.obj_idx[ k ] ,
                 d.c0[ d.obj_idx[ k ] ] + dir[ d.grad_idx[ k ] ] / d.w };
   std::sort( upd.begin() , upd.end() );
   Function::Subset nms( upd.size() );
   Function::Vec_FunctionValue nc( upd.size() );
   for( std::size_t k = 0 ; k < upd.size() ; ++k ) {
    nms[ k ] = upd[ k ].first;
    nc[ k ]  = upd[ k ].second;
    }
   if( d.dq )
    d.dq->modify_linear_coefficients( std::move( nc ) , std::move( nms ) ,
                                      true );
   else
    d.lin->modify_coefficients( std::move( nc ) , std::move( nms ) , true );
   continue;
   }

  Function::Vec_FunctionValue nc( n , 0 );
  if( alpha )
   for( Index i = 0 ; i < n ; ++i )
    nc[ i ] = d.c0[ i ];
  for( Index k = 0 ; k < d.obj_idx.size() ; ++k )
   nc[ d.obj_idx[ k ] ] += dir[ d.grad_idx[ k ] ] / d.w;

  if( d.dq )
   d.dq->modify_linear_coefficients( std::move( nc ) ,
                                     Function::Range( 0 , n ) );
  else
   d.lin->modify_coefficients( std::move( nc ) , Function::Range( 0 , n ) );
  }
 }

/*--------------------------------------------------------------------------*/

void FrankWolfeSolver::run_LMOs( bool changedvars )
{
 ++f_n_lmo;

 // run one LMO ( solve + materialize the vertex into the sub-Block variables )
 auto run_one = [ changedvars ]( SubBlockData & d ) {
  try {
   d.status = d.lmo->compute( changedvars );
   // an LMO stopped (say, by its time limit) before finding any point, or
   // finding the sub-Block infeasible, has no vertex to give
   d.has_v = ( d.status != kInfeasible ) && d.lmo->has_var_solution();
   if( ! d.has_v )
    return;
   d.value  = d.w * d.lmo->get_var_value();   // M_j(v_j), weighted
   d.lmo->get_var_solution();           // materialize v_j into the variables
   }
  catch( ... ) { d.excp = std::current_exception(); }
  };

 // the channel of the father holds the changes of the costs that scatter()
 // writes, and only them: while the LMOs run the father has back the
 // default channel it had before compute(), so that what an LMO changes in
 // its sub-Block (say, the constraints a :MILPSolver separates) goes where
 // it would go without FrankWolfeSolver, rather than being emptied by the
 // next scatter() or discarded with the channel. On the parallel path each
 // sub-Block has besides a channel of its own in the father as default one,
 // since a GroupModification is not thread-safe and the LMOs would otherwise
 // add to that of a default channel above them from several threads at
 // once: the channel is in the father, and not in the sub-Block, because
 // the Modification of a channel of the sub-Block would not reach its
 // Solver, the LMO first. The thread that called run_LMOs() ships those
 // channels that are not empty, in the order of the sub-Block, once the
 // LMOs are done. The guard does all of it however the method is left.
 const int maxth = max_thread( f_max_thread );
 bool par = ( maxth > 1 ) && ( f_nsb > 1 );

 // a sub-Block with a default channel of its own keeps it, and then the
 // LMOs run one after the other, as the channel may be one above it
 for( const auto & d : v_sb )
  if( d.block->get_default_channel() ) {
   par = false;
   break;
   }

 struct ChannelGuard {
  FrankWolfeSolver * fw;
  bool swapped = false;
  std::vector< std::pair< Observer::ChnlName , GroupModification * > > sb;
  ~ChannelGuard() {
   for( Index j = 0 ; j < sb.size() ; ++j ) {
    if( ! sb[ j ].first )
     continue;
    try {
     fw->v_sb[ j ].block->set_default_channel( 0 );
     fw->f_Block->close_channel( sb[ j ].first , false ,
                                 sb[ j ].second->sub_Modifications().empty() );
     }
    catch( ... ) {}
    }
   if( swapped )
    try { fw->f_Block->set_default_channel( fw->f_chnl ); }
    catch( ... ) {}
   }
  } cguard{ this };

 if( f_chnl && ( f_Block->get_default_channel() == f_chnl ) ) {
  try {
   f_Block->set_default_channel( f_old_chnl );
   }
  catch( std::invalid_argument & ) {  // closed meanwhile [see
   f_old_chnl = 0;                    // close_father_channel()]
   f_Block->set_default_channel( 0 );
   }
  cguard.swapped = true;
  }

 if( par ) {
  cguard.sb.resize( f_nsb , { 0 , nullptr } );
  for( Index j = 0 ; j < f_nsb ; ++j ) {
   auto gm = std::make_unique< GroupModification >();
   cguard.sb[ j ] = { f_Block->open_channel( 0 , gm.get() ) , gm.get() };
   gm.release();                      // now owned by the channel
   v_sb[ j ].block->set_default_channel( cguard.sb[ j ].first );
   }
  }

 // sequential path (intMaxThread 1, a single sub-Block or a default channel
 // of a sub-Block); 0 is one thread per core [see
 // ThinComputeInterface::max_thread()]
 if( ! par ) {
  for( auto & d : v_sb )
   run_one( d );
  }
 else {
  // parallel path: each LMO runs on its own (distinct) sub-Block, with the
  // FrankWolfeSolver identity lent to its :Solver (so lock( f_id ) on the
  // already-f_id-owned sub-Block never contends); load-balanced via an atomic
  // counter, the main thread participating. Each LMO writes only into its
  // own sub-Block, its own SubBlockData slot and the channel of its
  // sub-Block [see above]; the Modification it issues also reach the
  // Solver of the sub-Block, whose queues are thread-safe.

  std::atomic< Index > next( 0 );
  auto chunk = [ & ]() {
   for( ; ; ) {
    Index i = next.fetch_add( 1 );
    if( i >= f_nsb )
     break;
    run_one( v_sb[ i ] );
    }
   };

  int nthreads = std::min< int >( maxth , int( f_nsb ) );
  // a thread that cannot be created (std::system_error) is left out, and
  // those that have been, the main one included, run all the LMOs
  std::vector< std::thread > pool;
  pool.reserve( nthreads - 1 );
  try {
   for( int t = 1 ; t < nthreads ; ++t )
    pool.emplace_back( chunk );
   }
  catch( const std::system_error & ) {}
  chunk();                                // the main thread participates
  for( auto & th : pool )
   th.join();
  }

 // re-throw (in the main thread) the first exception, if any, on either
 // path, forgetting the others so that the next call does not see them
 std::exception_ptr first;
 for( auto & d : v_sb )
  if( d.excp ) {
   if( ! first )
    first = d.excp;
   d.excp = nullptr;
   }
 if( first )
  std::rethrow_exception( first );

 // a sub-Block whose (relaxed) feasible region is empty makes the product
 // region -- hence the father -- infeasible; a sub-Block with no vertex
 // leaves no step to take, and the method stops where it is
 f_lmo_stop = kOK;
 for( const auto & d : v_sb )
  if( d.status == kInfeasible ) {
   f_lmo_stop = kInfeasible;
   break;
   }
  else
   if( ( ! d.has_v ) && ( f_lmo_stop == kOK ) )
    f_lmo_stop = ( d.status == kOK ) ? kError : d.status;
 }

/*--------------------------------------------------------------------------*/

char FrankWolfeSolver::guts_of_process_modifications(
						  const Modification * mod )
 const
{
 // NBModification: the inner Block changed fundamentally -> full re-analysis
 if( dynamic_cast< const NBModification * >( mod ) )
  return( 4 );

 // GroupModification: the union of what its sub-Modification require
 if( const auto gm = dynamic_cast< const GroupModification * >( mod ) ) {
  char w = 0;
  for( const auto & sm : gm->sub_Modifications() )
   w |= guts_of_process_modifications( sm.get() );
  return( w );
  }

 // a change of the *active variables* of a Function (father or sub-Block
 // Objective) changes the scatter map -> structural re-analysis
 if( dynamic_cast< const C05FunctionModVarsAddd * >( mod ) ||
     dynamic_cast< const C05FunctionModVarsRngd * >( mod ) ||
     dynamic_cast< const C05FunctionModVarsSbst * >( mod ) ) {
  const auto fm = static_cast< const FunctionMod * >( mod );
  const auto f = fm->function();
  if( f == f_fun )
   return( 4 );
  for( const auto & d : v_sb )
   if( f == d.fun )
    return( 4 );
  return( 8 );  // vars of some other Function (e.g. a Constraint): feasibility
  }

 // a coefficient change of an Objective Function (no variable change)
 if( const auto fm = dynamic_cast< const FunctionMod * >( mod ) ) {
  const auto f = fm->function();
  if( f == f_fun )
   return( 1 );  // the father Objective changed
  for( const auto & d : v_sb )
   if( f == d.fun )
    return( 2 );  // a sub-Block Objective changed

  // a FunctionMod on some other Function: if it is the Function of an
  // FRowConstraint and the change surely cannot *tighten* it, the active-set
  // atoms stay feasible and no check is needed. This is the relax test of
  // LagBFunction: a constraint lhs <= f(x) <= rhs whose f shifts by a known
  // amount cannot be newly violated when shift > 0 and there is no upper bound
  // (rhs == +INF), or shift < 0 and there is no lower bound (lhs == -INF);
  // the same holds when the change is only known to lie in an interval
  // [see FunctionMod::shift_lower()], whose ends say the direction
  if( const auto c =
      dynamic_cast< const FRowConstraint * >( f->get_Observer() ) ) {
   const auto INF = Inf< FunctionValue >();
   if( ( ( fm->shift_lower() >= 0 ) && ( c->get_rhs() >=  INF ) ) ||
       ( ( fm->shift_upper() <= 0 ) && ( c->get_lhs() <= -INF ) ) )
    return( 0 );  // surely relaxing: nothing to do
   }

  return( 8 );    // may tighten the feasible region: re-check
  }

 // From here on, Modification that may change the *feasible region*: an
 // active-set atom may have become infeasible. We mirror the "relax test" of
 // LagBFunction, returning the feasibility bit (8) only when the change can
 // tighten the region, and 0 when it surely cannot (the atoms stay feasible).

 // VariableMod: a ColVariable changed status (fixed/unfixed, integrality,
 // sign, unitary). The atoms stay feasible iff every attribute was either
 // unchanged or *relaxed* (a restriction removed); a newly added restriction
 // (e.g. the variable was *fixed*, or made integer/positive/negative/unitary)
 // may exclude them. The per-attribute test
 // "( curr == old ) || ( !curr && old )" is true exactly when that attribute
 // was not newly added.
 if( const auto tmod = dynamic_cast< const VariableMod * >( mod ) ) {
  const auto xj = dynamic_cast< const ColVariable * >( tmod->variable() );
  if( ! xj )
   return( 8 );  // unknown Variable type: worst case
  const auto os = tmod->old_state();
  auto relaxed = []( bool curr , bool old ) { return( ( curr == old ) ||
                                                      ( ! curr && old ) ); };
  if( relaxed( xj->is_fixed()    , xj->is_fixed( os )    ) &&
      relaxed( xj->is_integer()  , xj->is_integer( os )  ) &&
      relaxed( xj->is_positive() , xj->is_positive( os ) ) &&
      relaxed( xj->is_negative() , xj->is_negative( os ) ) &&
      relaxed( xj->is_unitary()  , xj->is_unitary( os )  ) )
   return( 0 );   // only relaxations / no change: atoms stay feasible

  // a restriction was added (e.g. a variable was *fixed*, or made integer /
  // positive). Block::is_feasible() checks the constraints and the variable
  // sign/integrality, but NOT the fixing (which is a Variable *status*, not a
  // constraint): an atom violating a new fixing would not be caught. We
  // therefore conservatively re-analyze and drop the active set (4) rather
  // than route it through the feasibility check (8).
  return( 4 );
  }

 // RowConstraintMod: a constraint's LHS/RHS changed. The feasible region may
 // shrink; the direction (an increase of RHS, or decrease of LHS, only
 // relaxes) cannot be detected without the previous value (same limitation as
 // LagBFunction), so we conservatively re-check.
 if( const auto tmod = dynamic_cast< const RowConstraintMod * >( mod ) ) {
  if( ( tmod->type() == RowConstraintMod::eChgLHS ) ||
      ( tmod->type() == RowConstraintMod::eChgRHS ) ||
      ( tmod->type() == RowConstraintMod::eChgBTS ) )
   return( 8 );
  }

 // ConstraintMod: a Constraint was relaxed or enforced. Enforcing shrinks the
 // feasible region (check); relaxing enlarges it (nothing to do).
 if( const auto tmod = dynamic_cast< const ConstraintMod * >( mod ) )
  return( tmod->type() == ConstraintMod::eEnforceConst ? 8 : 0 );

 // BlockModAD: a dynamic Variable/Constraint was added/deleted. By the SMS++
 // semantics (un-generated dynamic Variable are "there at their default", so
 // generating one cannot make a feasible Solution infeasible; a fortiori
 // deleting a dynamic Constraint cannot either), only *deleting a Variable* or
 // *adding a Constraint* can shrink the feasible region.
 if( const auto tmod = dynamic_cast< const BlockModAD * >( mod ) )
  return( ( tmod->is_variable() && ( ! tmod->is_added() ) ) ||
          ( ( ! tmod->is_variable() ) && tmod->is_added() ) ? 8 : 0 );

 // any other Block change may arbitrarily violate feasibility -> re-check
 if( dynamic_cast< const BlockMod * >( mod ) )
  return( 8 );

 // unrecognized Modification: take the safe route and re-check (more
 // conservative than LagBFunction, which ignores it)
 return( 8 );
 }

/*--------------------------------------------------------------------------*/

void FrankWolfeSolver::process_modifications( void )
{
 // drain the Modification queue (filled by add_Modification while the solver
 // is not inhibited, i.e. between two compute()) and accumulate what changed
 char what = 0;

 {
  FlagLock lck( f_mod_lock );  // also if the processing throws
  for( auto & mod : v_mod )
   what |= guts_of_process_modifications( mod.get() );
  v_mod.clear();
  }

 if( ! what )
  return;

 // a structural change (variables / NBModification), or the conservative
 // eModReset policy, re-analyzes everything from scratch and discards the warm
 // start (the active set)
 if( ( f_handle_mod == eModReset ) || ( what & 4 ) ) {
  analyze_father();
  analyze_subBlocks();
  clear_active_set();
  delete f_x;
  f_x = nullptr;
  f_has_sol = false;
  return;
  }

 // eModFine, objective-only change: keep the active set warm-started (its
 // atoms remain feasible), updating only the cached information they depend
 // on.

 if( what & 1 )       // the father Objective changed -> re-cache its quadratic
  analyze_father();   // structure; the atoms' values and costs are unaffected

 if( what & 2 ) {     // a sub-Block Objective changed -> re-snapshot c0 and
		      // fix
  snapshot_c0();      // up the (now stale) atom costs f_ci

  // an *aggregate* atom's f_ci is the convex combination of the costs of the
  // (now discarded) atoms it merged, not h() evaluated at its point: with a
  // bounded active set (aggregation possible) and nonlinear sub-Block costs it
  // cannot be recomputed exactly, so the warm start is dropped instead
  bool any_quad = false;
  for( const auto & d : v_sb )
   if( d.dq ) { any_quad = true; break; }

  if( ( f_max_atoms > 0 ) && any_quad ) {
   clear_active_set();
   delete f_x;
   f_x = nullptr;
   f_has_sol = false;
   }
  else
   recompute_atom_costs();
  }

 if( ( what & 8 ) && f_has_sol )  // a sub-Block feasible region may have
				  // changed
  feasibility_check();            // -> drop the atoms that became infeasible
 }

/*--------------------------------------------------------------------------*/

void FrankWolfeSolver::feasibility_check( void )
{
 // drop the active-set atoms that have become infeasible after a change of a
 // sub-Block feasible region, then rebuild the iterate from the survivors.
 // Each atom is a father Solution: write it into the Block and ask the father
 // Block (which recurses into the sub-Block) whether it is feasible.
 for( Index i = 0 ; i < f_aset.size() ; ) {
  f_aset[ i ].f_sol->write( f_Block );
  if( f_Block->is_feasible() )
   ++i;
  else {
   delete f_aset[ i ].f_sol;
   f_aset.erase( f_aset.begin() + i );
   }
  }

 if( ! f_aset.empty() ) {
  // re-normalize the surviving weights to sum to 1 and rebuild the iterate
  // x = sum_i lambda_i atom_i (a convex combination of feasible points, hence
  // feasible)
  double W = 0;
  for( const auto & el : f_aset )
   W += el.f_weight;
  for( auto & el : f_aset )
   el.f_weight /= W;

  delete f_x;
  f_x = nullptr;
  for( const auto & el : f_aset )
   if( ! f_x )
    f_x = el.f_sol->scale( el.f_weight );
   else
    f_x->sum( el.f_sol , el.f_weight );
  return;
  }

 // no surviving atom -- this is the only case for vanilla (which keeps no
 // active set): keep the iterate itself if it is still feasible (warm start
 // across a feasible-region change that did not exclude it), else cold restart
 if( f_x ) {
  f_x->write( f_Block );
  if( ! f_Block->is_feasible() ) {
   delete f_x;
   f_x = nullptr;
   f_has_sol = false;
   }
  }
 else
  f_has_sol = false;
 }

/*--------------------------------------------------------------------------*/

void FrankWolfeSolver::recompute_atom_costs( void )
{
 // recompute each active-set atom's sub-Block cost f_ci = sum_j h_j(atom_j)
 // after a change of the sub-Block objectives. Between two compute() the
 // sub-Block objectives are at their original c0 (the per-iteration scatter is
 // undone), so writing the atom's father Solution into the Block and
 // evaluating each sub-Block Objective yields exactly the (new) sum_j
 // h_j(atom_j).
 for( auto & a : f_aset ) {
  a.f_sol->write( f_Block );
  OFValue ci = 0;
  for( auto & d : v_sb ) {
   d.fun->compute( true );
   ci += d.w * d.fun->get_value();
   }
  a.f_ci = ci;
  }

 // the iterate f_x is left as is (it is a convex combination of the same
 // atoms, still feasible); only its associated value will be recomputed next
 // compute()
 }

/*--------------------------------------------------------------------------*/

int FrankWolfeSolver::compute( bool changedvars )
{
 if( ! f_Block )
  throw( std::logic_error(
    "FrankWolfeSolver::compute: no Block registered" ) );

 // the parameters are checked before anything is locked, so that a refusal
 // leaves the Solver and the Block as they were
 if( ( f_init_point == eInitBlock ) && ( f_algorithm != AlgVanilla ) )
  throw( std::invalid_argument( "FrankWolfeSolver::compute: intInitPoint "
                                "eInitBlock needs intAlgorithm AlgVanilla" ) );
 if( ( f_direction == eDirPrimalDual ) && ( f_algorithm != AlgVanilla ) )
  throw( std::invalid_argument( "FrankWolfeSolver::compute: intFWDirection "
                          "eDirPrimalDual needs intAlgorithm AlgVanilla" ) );

 // lock the Solver against concurrent compute() from other threads: every
 // Solver has an internal recursive mutex (see Solver::lock()). It is released
 // before every return below (and in the catch).
 lock();

 // lock the father Block (LagrangianDualSolver pattern) - - - - - - - - - - -

 bool owned = f_Block->is_owned_by( f_id );
 if( ( ! owned ) && ( ! f_Block->lock( f_id ) ) ) {
  unlock();
  return( kBlockLocked );
  }

 // what follows may throw with the Solver and the Block locked: they are
 // unlocked before the exception goes out
 try {
  // process any Modification arrived from the sub-Block since the last
  // compute() (lazily), possibly rebuilding the cached structure, *before*
  // acquiring the LMO (a structural change rebuilds v_sb)
  process_modifications();

  acquire_LMOs();

  // LMOLinear requires purely linear sub-Block objectives (no quadratic
  // term to keep in the oracle); use LMOQuad/LMOFull otherwise
  if( f_lmo_obj == LMOLinear )
   for( auto & d : v_sb )
    if( d.dq )
     throw( std::logic_error( "FrankWolfeSolver: LMOLinear requires "
      "LinearFunction sub-Block objectives; use LMOQuad/LMOFull otherwise" ) );

  // the balls and the boxes of eDirPrimalDual, read before anything changes
  if( f_direction == eDirPrimalDual )
   analyze_sets();
  }
 catch( ... ) {
  if( ! owned )
   f_Block->unlock( f_id );
  unlock();
  throw;
  }

 // inhibit while running: the scatter() (and the final restore_objectives())
 // change the sub-Block objectives, which are "self-inflicted" Modification to
 // be ignored; external Modification queued meanwhile are kept (inhibit only
 // drops new incoming ones)
 inhibit_Modification( true );

 // every iteration rewrites the linear costs of all the sub-Block
 // Objectives, and restore_objectives() sets them back at the end. The
 // Modification are needed by the sub-Block themselves (which may translate
 // them into their physical data) and by their Solver, the LMO first, but
 // not by the other Solver of the father and of its ancestors: the net
 // change for them is none, and a Solver that does not compute meanwhile
 // would only pile them up. Hence the father gets a channel of its own as
 // default one while the method runs: the Modification of the sub-Block
 // reach the sub-Block and its Solver as before, and stop in the channel,
 // which scatter() empties each time and which is discarded at the end if
 // the costs are those at the beginning, or else shipped with the last
 // Modification, which bring the others to the state of the Block. While
 // the LMOs run, the father has its previous default channel back, so that
 // what they change in their sub-Block is not in it [see run_LMOs()]. The
 // guard closes it on every way out of the method, exceptions comprised.
 struct ChannelGuard {
  FrankWolfeSolver * fw;
  ~ChannelGuard() {
   try { fw->close_father_channel(); }
   catch( ... ) {}
   }
  } guard{ this };

 // the values in the log with all the digits that tell two runs apart, the
 // precision the stream had being given back on every way out of the method
 struct PrecisionGuard {
  std::ostream * log;
  std::streamsize prec;
  ~PrecisionGuard() { if( log ) log->precision( prec ); }
  } pguard{ f_log , f_log ? f_log->precision( 12 ) : 0 };

 f_n_accepted = f_n_rejected = f_n_corrected = f_n_lmo = 0;
 f_last_step.clear();
 f_best_bound = f_max ? Inf< OFValue >() : - Inf< OFValue >();

 // the pieces kept from a previous compute() are linearizations of the
 // linking function as it was then, which a Modification may have changed
 // since: below it no more, they would give a direction and a bound that
 // are not valid, and they are dropped
 f_pgrad.clear();
 f_agg.clear();
 f_pd_w.clear();
 drop_master();

 int status;
 try {
  open_father_channel();
  status = ( f_algorithm == AlgVanilla ) ? compute_vanilla( changedvars )
                                         : compute_active_set( changedvars );
  }
 catch( ... ) {
  if( f_modified )
   restore_objectives( false );
  close_father_channel();
  inhibit_Modification( false );
  if( ! owned )
   f_Block->unlock( f_id );
  unlock();
  throw;
  }

 // leave the Block pristine between two solves: undo the last scatter so any
 // external change to the sub-Block objectives is "clean" (issued normally, so
 // the bridge and the LMO are notified; ignored by us, being inhibited)
 if( f_modified )
  restore_objectives( false );
 close_father_channel();
 inhibit_Modification( false );

 if( ! owned )
  f_Block->unlock( f_id );

 // final-summary log (intLogVerb >= 1): one line per compute() call with the
 // iteration count, the final value and gap, the status, and (for the
 // active-set variants) the size of the active set
 if( f_log && ( f_log_verb >= 1 ) ) {
  *f_log << "FrankWolfeSolver: " << f_niter << " iters, value " << f_value
         << ", gap " << f_last_gap << ", status " << status;
  if( f_algorithm != AlgVanilla )
   *f_log << ", |A| " << f_aset.size();
  if( f_n_accepted + f_n_rejected ) {
   *f_log << ", directions " << f_n_accepted << " taken and "
          << f_n_rejected << " refused";
   if( f_n_corrected )
    *f_log << " (" << f_n_corrected << " corrected)";
   }
  *f_log << ", LMO " << f_n_lmo;
  *f_log << std::endl;
  }

 unlock();
 return( status );
 }

/*--------------------------------------------------------------------------*/

int FrankWolfeSolver::run_event( int type )
{
 // invoke the registered handlers of this event type in order, stopping at the
 // first that does not return eContinue (BundleSolver pattern); that response
 // (eForceContinue / eStopOK / eStopError) drives the caller's reaction
 for( auto & ev : v_events[ type ] ) {
  int res = ev();
  if( res != eContinue )
   return( res );
  }
 return( eContinue );
 }

/*--------------------------------------------------------------------------*/

Solver::OFValue FrankWolfeSolver::stab_weight( void ) const
{
 // how much the master problem is stabilized. A dblFWt of its own is taken as
 // it is; a negative one says to take it from the problem, i.e. from the
 // strong convexity of the father, which for a quadratic objective is the
 // smallest eigenvalue of its Hessian [see analyze_father()]. That may be 0,
 // and then there is no stabilization and the direction is the gradient
 return( f_t < 0 ? f_t_auto : f_t );
 }

/*--------------------------------------------------------------------------*/

Solver::OFValue FrankWolfeSolver::eval_modified_objective( void )
{
 // sum_j M_j evaluated at the current Block point ( = <grad F, point> for the
 // linearized total objective, the sub-Block objectives being the modified
 // M_j = <alpha c_j + g_j, .> [+ beta q_j] )

 OFValue s = 0;
 for( auto & d : v_sb ) {
  d.fun->compute( true );
  s += d.w * d.fun->get_value();
  }
 return( s );
 }

/*--------------------------------------------------------------------------*/

void FrankWolfeSolver::capture_father_values(
                              std::vector< Function::FunctionValue > & dst )
{
 const Index G = Index( f_grad.size() );
 dst.resize( G );
 for( Index p = 0 ; p < G ; ++p )
  dst[ p ] = static_cast< ColVariable * >(
                            f_fun->get_active_var( p ) )->get_value();
 }

/*--------------------------------------------------------------------------*/

Solver::OFValue FrankWolfeSolver::quad_form(
                       const std::vector< Function::FunctionValue > & a ,
                       const std::vector< Function::FunctionValue > & b )
{
 // 1/2 <d, A d> with d = b - a and A the father Hessian = sum_p a_p d_p^2 +
 // sum_{(r,c)} q_rc d_r d_c (off-diagonal, each pair once)

 const Index G = Index( f_grad.size() );
 OFValue Q = 0;
 for( Index p = 0 ; p < G ; ++p ) {
  OFValue dp = b[ p ] - a[ p ];
  Q += f_father_diag[ p ] * dp * dp;
  }
 for( const auto & [ r , c , q ] : f_father_offdiag )
  Q += q * ( b[ r ] - a[ r ] ) * ( b[ c ] - a[ c ] );
 return( Q );
 }

/*--------------------------------------------------------------------------*/

int FrankWolfeSolver::compute_vanilla( bool changedvars )
{
 bool all_lin = true;
 for( auto & d : v_sb )
  if( d.dq ) { all_lin = false; break; }

 // intCvxComb: eObjCvxComb solves the Dantzig-Wolfe / "disaggregated" problem
 // (P2) -- the sub-Block cost is the convex combination of the vertex costs,
 // tracked in cbar below -- while eObjAtX solves the genuine composite problem
 // (P1) -- the sub-Block cost is re-evaluated at the iterate (= mx_sum - gx).
 // The two coincide for linear sub-Block objectives. In (P2) the sub-Block
 // term is linear in the step, so the exact line search is available whenever
 // the father is quadratic (even with quadratic sub-Block objectives); in (P1)
 // it is (for now) available only for linear sub-Block objectives (else
 // agnostic).
 const bool cvx = ( f_cvx_comb == eObjCvxComb );
 bool exact = f_dq_father && ( cvx || all_lin ) &&
              ( ( f_line_search == LSExact ) || ( f_line_search == LSAuto ) );

 auto t_start = std::chrono::steady_clock::now();
 auto elapsed = [ & ]() {
  return( std::chrono::duration< double >(
           std::chrono::steady_clock::now() - t_start ).count() ); };

 // whether a gap is small enough to stop, against dblRelAcc and dblAbsAcc
 auto small_gap = [ this ]( OFValue gap ) {
  return( ( gap <= f_rel_acc * std::max( OFValue( 1 ) ,
                                         std::abs( f_value ) ) ) ||
          ( std::isfinite( f_abs_acc ) && ( gap <= f_abs_acc ) ) ); };

 const Index G = Index( f_grad.size() );

 // <grad f_father(x), val> over the father active variables
 auto grad_dot = [ this , G ]( const std::vector< FunctionValue > & val ) {
  OFValue s = 0;
  for( Index p = 0 ; p < G ; ++p )
   s += f_grad[ p ] * val[ p ];
  return( s ); };

 /* The same with what the oracle has actually been given, which is the
  * gradient unless a direction has been built out of more than it: the
  * objectives the oracle minimizes carry that vector, so the values it
  * reports are in those units, and taking them out is what leaves the cost
  * of the sub-Block alone. With the gradient the two coincide and nothing
  * changes [see bundle_direction()]. */

 auto dir_dot = [ this , G ]( const std::vector< FunctionValue > & val ) {
  const auto & dir = p_dir ? *p_dir : f_grad;
  OFValue s = 0;
  for( Index p = 0 ; p < G ; ++p )
   s += dir[ p ] * val[ p ];
  return( s ); };

 // initialization. Warm start: if a previous compute() left a (still feasible)
 // iterate -- which process_modifications keeps across an objective-only
 // change and drops on a structural/feasibility change -- reuse it as x0; the
 // loop below re-optimizes from it. The convex-combination cost cbar is
 // reseeded to the cost evaluated at x0: exact for linear sub-Block objectives
 // (where cbar == the re-evaluation), and washed out by the open-loop weights
 // otherwise. Cold start: a first LMO at the current point gives x0 = v0 and
 // cbar = sum_j h_j(v0_j) = mv_init - <g,v0> (the x-independent part).
 OFValue cbar;
 if( f_has_sol && f_x ) {
  f_x->write( f_Block );
  cbar = 0;                          // cbar = sum_j h_j(x0) at the warm
				     // iterate
  for( auto & d : v_sb ) {
   d.fun->compute( true );
   cbar += d.fun->get_value();
   }
  }
 else
  if( f_init_point == eInitBlock ) {
   // the current values of the Variable are the starting point, and the
   // sub-Block cost there is what the convex combination starts from
   delete f_x;
   f_x = f_Block->get_Solution( nullptr , false );
   cbar = 0;
   for( auto & d : v_sb ) {
    d.fun->compute( true );
    cbar += d.fun->get_value();
    }
   f_has_sol = true;
   }
 else {
  evaluate_gradient();
  p_dir = & f_grad;          // nothing recorded yet: this is the gradient
  scatter();
  run_LMOs( true );
  if( f_lmo_stop != kOK ) { f_has_sol = false; return( f_lmo_stop ); }
  OFValue mv_init = 0;
  for( auto & d : v_sb )
   mv_init += d.value;
  delete f_x;
  f_x = f_Block->get_Solution( nullptr , false );
  capture_father_values( f_vval );
  cbar = mv_init - grad_dot( f_vval );          // sum_j h_j(v0_j)
  f_has_sol = true;
  }

 const bool primal_dual = ( f_direction == eDirPrimalDual );

 // under eDirPrimalDual, whether the step of the previous iteration has been
 // refused, leaving the iterate, the value and the gradient as they were
 bool stay = false;
 OFValue father_val = 0;

 int status = kStopIter;
 double lastETT = 0;            // last time the eEveryTTime events were fired

 for( int t = 0 ; ; ++t ) {
  if( t >= f_max_iter )         { status = kStopIter; break; }
  if( elapsed() >= f_max_time ) { status = kStopTime; break; }

  // periodic events (eEverykIteration / eEveryTTime); a handler may stop us
  if( f_everyk && ! ( t % f_everyk ) ) {
   int ev = run_event( eEverykIteration );
   if( ev == eStopOK )    { status = kOK;    break; }
   if( ev == eStopError ) { status = kError; break; }
   }
  if( f_every_t && ( elapsed() >= lastETT + f_every_t ) ) {
   lastETT = elapsed();
   int ev = run_event( eEveryTTime );
   if( ev == eStopOK )    { status = kOK;    break; }
   if( ev == eStopError ) { status = kError; break; }
   }

  f_x->write( f_Block );
  if( ! stay ) {
   evaluate_gradient();
   father_val = f_fun->get_value();
   capture_father_values( f_xval );
   }
  stay = false;
  bundle_direction( father_val );

  /* The oracle is asked with the direction, and asked again with the
   * gradient if the step towards the vertex it gives does not keep the
   * fraction dblFWAccept of the bound the direction gives, unless that bound
   * is already small enough to stop [see the class documentation]. */

  OFValue mx_sum , mv_sum , cv , gx , cost_x , gap;
  // what the step is taken along, for the per-iteration log: 'G' the
  // gradient, 'B' the direction of the master, 'C' the same corrected, 'F'
  // the gradient the oracle has been asked again with after a refusal, 'R'
  // a step of eDirPrimalDual refused and not taken
  const bool master_grad = ( p_dir == & f_grad );
  bool corrected = false;
  bool fell_back = false;
  for( ; ; ) {
   scatter();
   mx_sum = eval_modified_objective();           // sum_j M_j(x_j)

   run_LMOs( true );
   if( f_lmo_stop != kOK )
    break;
   mv_sum = 0;
   for( auto & d : v_sb )
    mv_sum += d.value;                            // sum_j M_j(v_j)
   capture_father_values( f_vval );
   if( primal_dual )
    f_pd_w = f_vval;                       // the vertex of the new aggregate

   gx = grad_dot( f_xval );               // <grad f_father(x), x>
   cv = mv_sum - dir_dot( f_vval );       // sum_j h_j(v_j)

   // the two quantities as the oracle has them, i.e. priced with the
   // direction it was given: these are what the bound is built out of [see
   // below], while the value and the line search want the gradient
   const OFValue dx = dir_dot( f_xval );
   const OFValue mv_dir = mv_sum;                 // min over X of <z*,.> + h
   const OFValue mx_dir = mx_sum;                 // <z*,x> + h(x)

   // what the value and the line search need is the vertex priced with the
   // gradient, whatever the oracle has been given to find it
   mv_sum = cv + grad_dot( f_vval );
   if( ! cvx )
    mx_sum += grad_dot( f_xval ) - dir_dot( f_xval );

   // cost_x = <grad f_father, x> + ( sub-Block cost at x ): in (P2) the latter
   // is the tracked convex combination cbar; in (P1) it is re-evaluated, i.e.
   // mx_sum - gx, so cost_x = mx_sum. Everything (value, gap, line search) is
   // then identical to the linear case with mx_sum replaced by cost_x.
   cost_x = cvx ? ( gx + cbar ) : mx_sum;

   f_value = father_val + ( cost_x - gx );

   /* The bound, whatever direction the oracle has been given. z* is a
    * sigma*-subgradient of the linking function at the current iterate, i.e.
    *
    *   f( y ) >= f( x ) + < z* , y - x > - sigma*   for every y ,
    *
    * so minimizing < z* , . > over the feasible set bounds the optimum from
    * below once < z* , x > and sigma* are put in, and the quantity below is
    * a valid gap. With the gradient it is the classical one, z* being the
    * gradient and sigma* zero [see bundle_direction()]. */

   OFValue cost_x_dir = cvx ? ( dx + cbar ) : mx_dir;
   gap = f_max ? ( mv_dir - cost_x_dir + f_sigma )
               : ( cost_x_dir - mv_dir + f_sigma );
   f_bound = f_max ? ( f_value + gap ) : ( f_value - gap );

   // the bound of this trial, and the one the tests use: with intFWBestLB
   // the best found so far, which this trial may improve
   const OFValue cert = gap;
   if( f_use_best ) {
    if( f_max ? ( f_bound < f_best_bound ) : ( f_bound > f_best_bound ) )
     f_best_bound = f_bound;
    f_bound = f_best_bound;
    gap = f_max ? ( f_best_bound - f_value ) : ( f_value - f_best_bound );
    }

   // the decrease the gradient promises along the step towards the vertex
   const OFValue dec = f_max ? ( mv_sum - cost_x ) : ( cost_x - mv_sum );

   // under eDirPrimalDual and eRejStay the oracle is asked once: a step that
   // does not pass the test is not taken, and what the trial has given is
   // its new bound
   if( primal_dual && ( f_on_reject == eRejStay ) ) {
    if( small_gap( gap ) || ( ( dec > 0 ) && ( dec >= f_accept * gap ) ) ) {
     if( p_dir != & f_grad )
      ++f_n_accepted;
     }
    else {
     ++f_n_rejected;
     stay = true;
     }
    break;
    }

   if( ( f_accept <= 0 ) || ( p_dir == & f_grad ) || small_gap( gap ) )
    break;

   if( dec >= f_accept * gap ) {
    ++f_n_accepted;
    break;
    }

   // refused: corrected once, if intFWOnReject asks for it and the direction
   // still decreases the function, else the gradient
   ++f_n_rejected;
   if( ( ! corrected ) && correct_direction( dec , cert ) )
    corrected = true;
   else {
    p_dir = & f_grad;
    f_sigma = 0;
    fell_back = true;
    }

   // under eDirPrimalDual the direction the oracle is now asked with is the
   // new aggregate, its vertex being the one the next trial gives
   if( primal_dual ) {
    f_agg = *p_dir;
    f_agg_b = father_val - dir_dot( f_xval ) - f_sigma;
    }
   }

  if( f_lmo_stop == kInfeasible ) {
   f_has_sol = false;
   status = kInfeasible;
   break;
   }
  if( f_lmo_stop != kOK ) {  // no vertex: the iterate stays as it is
   status = f_lmo_stop;
   break;
   }

  f_niter = t; f_last_gap = gap;             // for the final-summary log

  const char dir_kind = stay ? 'R' : fell_back ? 'F' : corrected ? 'C'
                       : ( master_grad || is_gradient( *p_dir ) ) ? 'G' : 'B';
  if( f_log && ( f_log_verb >= 2 ) )         // per-iteration log
   *f_log << "  FW it " << t << ": value " << f_value << ", gap " << gap
          << ", dir " << dir_kind << ", LMO " << f_n_lmo
          << ", pieces " << f_n_support << ", bound " << f_bound
          << ", time " << elapsed() << std::endl;

  OFValue rel_thr = f_rel_acc * std::max( OFValue( 1 ) , std::abs( f_value ) );
  if( ( gap <= rel_thr ) ||
      ( std::isfinite( f_abs_acc ) && ( gap <= f_abs_acc ) ) ) {


   if( ( gap <= rel_thr ) ||
       ( std::isfinite( f_abs_acc ) && ( gap <= f_abs_acc ) ) ) {
    // eBeforeTermination: a handler may veto the optimality stop
    int ev = run_event( eBeforeTermination );
    if( ev != eForceContinue ) {
     status = ( ev == eStopError ) ? kError : kOK;
     break;
     }
    }
   }

  // a refused step of eDirPrimalDual is not taken
  if( stay )
   continue;

  OFValue gamma;
  if( exact ) {
   OFValue gd = mv_sum - cost_x;                 // d/dgamma at gamma=0 ( <0
						 // good )
   OFValue Q = quad_form( f_xval , f_vval );     // 1/2 <v-x, A(v-x)>
   if( std::abs( Q ) > 1e-12 )
    gamma = std::min( OFValue( 1 ) ,
                      std::max( OFValue( 0 ) , - gd / ( 2 * Q ) ) );
   else
    gamma = ( ( f_max && ( gd > 0 ) ) || ( ( ! f_max ) && ( gd < 0 ) ) )
            ? OFValue( 1 ) : OFValue( 0 );
   }
  else
   if( f_line_search == LSFixed )
    gamma = f_step;
   else
    gamma = OFValue( 2 ) / OFValue( t + 2 );     // Agnostic open-loop rule

  if( f_log && ( f_log_verb >= 2 ) )         // x_{k+1} - x_k = gamma ( v - x )
   log_step( gamma , f_vval , f_xval );

  // x <- ( 1 - gamma ) x + gamma v ; cbar <- ( 1 - gamma ) cbar + gamma cv
  Solution * v_sol = f_Block->get_Solution( nullptr , false );
  Solution * nx = f_x->scale( 1 - gamma );
  nx->sum( v_sol , gamma );
  delete v_sol;
  delete f_x;
  f_x = nx;
  cbar = ( 1 - gamma ) * cbar + gamma * cv;
  }

 f_x->write( f_Block );
 return( status );
 }

/*--------------------------------------------------------------------------*/

int FrankWolfeSolver::compute_active_set( bool changedvars )
{
 // Away-step Frank-Wolfe (AlgAwayStep) and Pairwise Frank-Wolfe
 // (AlgBPCG), both maintaining an active set x = sum_i lambda_i atom_i.

 const bool pairwise = ( f_algorithm == AlgBPCG );

 bool all_lin = true;
 for( auto & d : v_sb )
  if( d.dq ) { all_lin = false; break; }

 // see compute_vanilla for intCvxComb: eObjCvxComb (cvx) solves the
 // Dantzig-Wolfe problem (P2), the sub-Block cost being the convex combination
 // cbar = sum_i lambda_i c_i of the active-set atom costs (c_i = Atom::f_ci,
 // already cached); eObjAtX solves the composite problem (P1) (sub-Block cost
 // re-evaluated at x, = mx_sum - gx). cost_x = <grad f_father, x> + sub-cost
 // unifies the two, with cost_x replacing mx_sum throughout.
 const bool cvx = ( f_cvx_comb == eObjCvxComb );
 bool exact = f_dq_father && ( cvx || all_lin ) &&
              ( ( f_line_search == LSExact ) || ( f_line_search == LSAuto ) );

 auto t_start = std::chrono::steady_clock::now();
 auto elapsed = [ & ]() {
  return( std::chrono::duration< double >(
           std::chrono::steady_clock::now() - t_start ).count() ); };

 // whether a gap is small enough to stop, against dblRelAcc and dblAbsAcc
 auto small_gap = [ this ]( OFValue gap ) {
  return( ( gap <= f_rel_acc * std::max( OFValue( 1 ) ,
                                         std::abs( f_value ) ) ) ||
          ( std::isfinite( f_abs_acc ) && ( gap <= f_abs_acc ) ) ); };

 const Index G = Index( f_grad.size() );
 const double drop_eps = 1e-9;

 // <grad f_father(x), val> over the father active variables
 auto grad_dot = [ this , G ]( const std::vector< FunctionValue > & val ) {
  OFValue s = 0;
  for( Index p = 0 ; p < G ; ++p )
   s += f_grad[ p ] * val[ p ];
  return( s ); };

 // the same with what the oracle has actually been given, which is the
 // gradient unless a direction has been built out of more than it: the
 // vertex it reports is priced in those units, and taking them out leaves
 // the cost of the sub-Block alone [see bundle_direction()]
 auto dir_dot = [ this , G ]( const std::vector< FunctionValue > & val ) {
  const auto & dir = p_dir ? *p_dir : f_grad;
  OFValue s = 0;
  for( Index p = 0 ; p < G ; ++p )
   s += dir[ p ] * val[ p ];
  return( s ); };

 // initialization: a first LMO gives x0 = v0; active set = { ( v0 , 1 ) }.
 // Warm start: if a previous compute() left a valid active set (which
 // process_modifications keeps across an objective-only Modification, fixing
 // up the atom costs f_ci), reuse it -- the loop below re-optimizes from the
 // current iterate. Otherwise (re)initialize from a single fresh LMO vertex.
 if( ! ( f_has_sol && f_x && ( ! f_aset.empty() ) ) ) {
  evaluate_gradient();
  scatter();
  run_LMOs( true );
  if( f_lmo_stop != kOK ) { f_has_sol = false; return( f_lmo_stop ); }
  OFValue mv_init = 0;
  for( auto & d : v_sb )
   mv_init += d.value;
  clear_active_set();
  delete f_x;
  f_x = f_Block->get_Solution( nullptr , false );                // x = v0
  { Atom a0;
    a0.f_sol = f_Block->get_Solution( nullptr , false );
    a0.f_weight = 1;
    a0.f_count = 1;
    capture_father_values( a0.f_val );
    a0.f_ci = mv_init - grad_dot( a0.f_val );   // <c, v0> ( x-independent )
    f_aset.push_back( std::move( a0 ) ); }
  f_has_sol = true;
  }

 std::vector< FunctionValue > a_val;   // away-atom father values

 int status = kStopIter;
 double lastETT = 0;            // last time the eEveryTTime events were fired

 for( int t = 0 ; ; ++t ) {
  if( t >= f_max_iter )         { status = kStopIter; break; }
  if( elapsed() >= f_max_time ) { status = kStopTime; break; }

  // periodic events (eEverykIteration / eEveryTTime); a handler may stop us
  if( f_everyk && ! ( t % f_everyk ) ) {
   int ev = run_event( eEverykIteration );
   if( ev == eStopOK )    { status = kOK;    break; }
   if( ev == eStopError ) { status = kError; break; }
   }
  if( f_every_t && ( elapsed() >= lastETT + f_every_t ) ) {
   lastETT = elapsed();
   int ev = run_event( eEveryTTime );
   if( ev == eStopOK )    { status = kOK;    break; }
   if( ev == eStopError ) { status = kError; break; }
   }

  // gradient and linearization at x
  f_x->write( f_Block );
  evaluate_gradient();
  OFValue father_val = f_fun->get_value();
  capture_father_values( f_xval );
  bundle_direction( father_val );

  // the oracle is asked with the direction, and asked again with the
  // gradient if the step towards its vertex does not pass the test of
  // dblFWAccept [see the same in the vanilla loop]; the away atom is chosen
  // before each call, which writes the atoms into the Block
  OFValue mx_sum , mv_sum , gx , cost_x , fw_gap , away_gap , La_a;
  Index a_idx;
  double lambda_a;
  // what the step is taken along, for the per-iteration log: 'G' the
  // gradient, 'B' the direction of the master, 'C' the same corrected, 'F'
  // the gradient the oracle has been asked again with after a refusal
  const bool master_grad = ( p_dir == & f_grad );
  bool corrected = false;
  bool fell_back = false;
  for( ; ; ) {
   scatter();
   mx_sum = eval_modified_objective();           // <grad F, x>

   // away vertex: the active-set atom a maximizing (minimizing, if eMax) the
   // (modified) objective <grad F, a>, the "worst" atom we want to move weight
   // away from. La_i = sum_j M_j(a_i) = <grad f_father(x), a_i> + c_i, where
   // c_i = f_ci is the x-INDEPENDENT part sum_j[ alpha <c_j,a_ij> + beta
   // q_j(a_ij) ] (the quadratic part included): so the cheap cached dot
   // product is exact, not just for linear children, but also (i) for any
   // *vertex* atom (where c_i is the cost at the vertex) and (ii) in
   // eObjCvxComb (P2) mode, where the value model is itself cbar = sum_i
   // lambda_i c_i, so the convex-combination cost of an *aggregate* atom is
   // exactly its f_ci. Only the eObjAtX (P1) mode with quadratic children and
   // aggregate atoms needs the atom written and re-evaluated at its
   // (fractional) point; everything else uses the O(G) cached form.
   const bool cached_argmax = all_lin || cvx;
   a_idx = 0;
   La_a = f_max ? Inf< OFValue >() : - Inf< OFValue >();
   for( Index i = 0 ; i < f_aset.size() ; ++i ) {
    OFValue La;
    if( cached_argmax )
     La = grad_dot( f_aset[ i ].f_val ) + f_aset[ i ].f_ci;
    else {
     f_aset[ i ].f_sol->write( f_Block );
     La = eval_modified_objective();
     }
    if( f_max ? ( La < La_a ) : ( La > La_a ) ) {
     La_a = La;
     a_idx = i;
     }
    }
   lambda_a = f_aset[ a_idx ].f_weight;
   a_val = f_aset[ a_idx ].f_val;   // away-atom father values (stored)

   // FW vertex: the LMO of grad F
   run_LMOs( true );
   if( f_lmo_stop != kOK )
    break;
   mv_sum = 0;
   for( auto & d : v_sb )
    mv_sum += d.value;                            // <grad F, v>
   capture_father_values( f_vval );

   // F(x) and the Frank-Wolfe gap (valid optimality bound). cost_x replaces
   // mx_sum: in (P2) the sub-Block cost at x is the convex combination cbar of
   // the atom costs ( cost_x = gx + cbar ); in (P1) it is mx_sum ( = gx + cost
   // re-evaluated at x ). The two coincide for linear sub-Block objectives.
   // the two quantities as the oracle has them, i.e. priced with the
   // direction it was given: these are what the bound is built out of [see
   // the same in the vanilla loop], while the value, the away atom and the
   // line search want the gradient
   const OFValue dx = dir_dot( f_xval );
   const OFValue mv_dir = mv_sum;                 // min over X of <z*,.> + h
   const OFValue mx_dir = mx_sum;                 // <z*,x> + h(x)

   // whatever the oracle has been given to find the vertex, what the value
   // and the line search need is the vertex priced with the gradient
   mv_sum += grad_dot( f_vval ) - dir_dot( f_vval );
   if( ! cvx )
    mx_sum += grad_dot( f_xval ) - dir_dot( f_xval );

   gx = grad_dot( f_xval );               // <grad f_father(x), x>
   OFValue cbar = 0;
   if( cvx )
    for( const auto & el : f_aset )
     cbar += el.f_weight * el.f_ci;               // sum_i lambda_i h(atom_i)
   cost_x = cvx ? ( gx + cbar ) : mx_sum;

   f_value = father_val + ( cost_x - gx );

   // the bound out of z* and sigma*, whatever the direction [see the vanilla
   // loop for why this is valid]; the away gap stays on the gradient, the
   // atom to take weight away from being chosen with it
   OFValue cost_x_dir = cvx ? ( dx + cbar ) : mx_dir;
   fw_gap   = f_max ? ( mv_dir - cost_x_dir + f_sigma )
                    : ( cost_x_dir - mv_dir + f_sigma );
   away_gap = f_max ? ( cost_x - La_a )   : ( La_a - cost_x );
   f_bound = f_max ? ( f_value + fw_gap ) : ( f_value - fw_gap );

   // the bound of this trial, and the one the tests use: with intFWBestLB
   // the best found so far, which this trial may improve
   const OFValue cert = fw_gap;
   if( f_use_best ) {
    if( f_max ? ( f_bound < f_best_bound ) : ( f_bound > f_best_bound ) )
     f_best_bound = f_bound;
    f_bound = f_best_bound;
    fw_gap = f_max ? ( f_best_bound - f_value ) : ( f_value - f_best_bound );
    }

   if( ( f_accept <= 0 ) || ( p_dir == & f_grad ) || small_gap( fw_gap ) )
    break;

   // the decrease the gradient promises along the step towards the vertex
   const OFValue dec = f_max ? ( mv_sum - cost_x ) : ( cost_x - mv_sum );
   if( dec >= f_accept * fw_gap ) {
    ++f_n_accepted;
    break;
    }

   // refused: corrected once, if intFWOnReject asks for it and the direction
   // still decreases the function, else the gradient
   ++f_n_rejected;
   if( ( ! corrected ) && correct_direction( dec , cert ) )
    corrected = true;
   else {
    p_dir = & f_grad;
    f_sigma = 0;
    fell_back = true;
    }
   }

  if( f_lmo_stop == kInfeasible ) {
   f_has_sol = false;
   status = kInfeasible;
   break;
   }
  if( f_lmo_stop != kOK ) {  // no vertex: the iterate stays as it is
   status = f_lmo_stop;
   break;
   }

  f_niter = t; f_last_gap = fw_gap;          // for the final-summary log

  const char dir_kind = fell_back ? 'F' : corrected ? 'C'
                       : ( master_grad || is_gradient( *p_dir ) ) ? 'G' : 'B';
  if( f_log && ( f_log_verb >= 2 ) )         // per-iteration log
   *f_log << "  FW it " << t << ": value " << f_value << ", gap " << fw_gap
          << ", |A| " << f_aset.size() << ", dir " << dir_kind
          << ", LMO " << f_n_lmo << ", pieces " << f_n_support
          << ", bound " << f_bound << ", time " << elapsed() << std::endl;

  OFValue rel_thr = f_rel_acc * std::max( OFValue( 1 ) , std::abs( f_value ) );


  if( ( fw_gap <= rel_thr ) ||
      ( std::isfinite( f_abs_acc ) && ( fw_gap <= f_abs_acc ) ) ) {
   // eBeforeTermination: a handler may veto the optimality stop
   // (eForceContinue)
   int ev = run_event( eBeforeTermination );
   if( ev != eForceContinue ) {
    status = ( ev == eStopError ) ? kError : kOK;
    break;
    }
   }

  // choose the step type and its data - - - - - - - - - - - - - - - - - - - -
  // step kinds: 0 = FW ( toward v ), 1 = away ( from a ), 2 = pairwise (
  // a->v )

  int kind;
  double gamma_max;
  OFValue gd;                  // <grad F, d>, d the (un-normalized) direction
  const std::vector< FunctionValue > * dfrom;  // d = (*dto) - (*dfrom)
  const std::vector< FunctionValue > * dto;

  if( pairwise ) {             // pairwise: move weight from a to v, d = a - v
   kind = 2;
   gamma_max = lambda_a;
   gd = La_a - mv_sum;         // <grad F, a - v>
   dfrom = &f_vval; dto = &a_val;
   }
  else                         // away-step: FW vs away
   if( ( fw_gap >= away_gap ) || ( lambda_a >= 1 - drop_eps ) ) {
    kind = 0;                  // FW step, d = x - v
    gamma_max = 1;
    gd = cost_x - mv_sum;      // d/dgamma along x - v ( cost_x for mx_sum )
    dfrom = &f_vval; dto = &f_xval;
    }
   else {
    kind = 1;                  // away step, d = a - x
    gamma_max = lambda_a / ( 1 - lambda_a );
    gd = La_a - cost_x;        // d/dgamma along a - x ( cost_x for mx_sum )
    dfrom = &f_xval; dto = &a_val;
    }

  // line search: x <- x - gamma d , gamma in [ 0 , gamma_max ] - - - - - - - -
  OFValue gamma;
  if( exact ) {
   OFValue Q = quad_form( *dfrom , *dto );        // 1/2 <d, A d>
   if( std::abs( Q ) > 1e-12 )
    gamma = std::min( OFValue( gamma_max ) ,
                      std::max( OFValue( 0 ) , gd / ( 2 * Q ) ) );
   else
    gamma = ( ( ! f_max && ( gd > 0 ) ) || ( f_max && ( gd < 0 ) ) )
            ? OFValue( gamma_max ) : OFValue( 0 );
   }
  else
   gamma = std::min( OFValue( gamma_max ) ,
                     f_line_search == LSFixed ? OFValue( f_step )
                     : OFValue( 2 ) / OFValue( t + 2 ) );

  if( f_log && ( f_log_verb >= 2 ) )         // x_{k+1} - x_k = - gamma d
   log_step( gamma , *dfrom , *dto );

  // apply the step: update the iterate and the active set - - - - - - - - - -

  // lambda to add ( or merge, by dedup ) a new FW vertex v with weight w
  OFValue v_ci = mv_sum - grad_dot( f_vval );   // <c, v> ( x-independent )
  auto add_vertex = [ & ]( Solution * v_sol , double w ) {
   Index j = find_atom( f_vval );
   if( j < f_aset.size() ) { f_aset[ j ].f_weight += w; delete v_sol; }
   else { Atom a; a.f_sol = v_sol; a.f_weight = w; a.f_count = 0;
          a.f_val = f_vval; a.f_ci = v_ci;
          f_aset.push_back( std::move( a ) ); }
   };

  if( kind == 0 ) {             // FW step: x <- (1-gamma) x + gamma v
   Solution * v_sol = f_Block->get_Solution( nullptr , false );
   Solution * nx = f_x->scale( 1 - gamma );
   nx->sum( v_sol , gamma );
   delete f_x; f_x = nx;
   for( auto & el : f_aset )
    el.f_weight *= ( 1 - gamma );
   add_vertex( v_sol , gamma );
   }
  else
   if( kind == 1 ) {            // away step: x <- (1+gamma) x - gamma a
    Solution * a_sol = f_aset[ a_idx ].f_sol;
    Solution * nx = f_x->scale( 1 + gamma );
    nx->sum( a_sol , - gamma );
    delete f_x; f_x = nx;
    for( auto & el : f_aset )
     el.f_weight *= ( 1 + gamma );
    f_aset[ a_idx ].f_weight -= gamma;
    }
   else {                       // pairwise step: x <- x + gamma ( v - a )
    Solution * v_sol = f_Block->get_Solution( nullptr , false );
    Solution * a_sol = f_aset[ a_idx ].f_sol;
    Solution * nx = f_x->scale( 1.0 );            // copy of x
    nx->sum( a_sol , - gamma );
    nx->sum( v_sol , gamma );
    delete f_x; f_x = nx;
    f_aset[ a_idx ].f_weight -= gamma;
    add_vertex( v_sol , gamma );
    }

  // drop atoms whose weight has vanished
  for( Index i = 0 ; i < f_aset.size() ; )
   if( f_aset[ i ].f_weight <= drop_eps ) {
    delete f_aset[ i ].f_sol;
    f_aset.erase( f_aset.begin() + i );
    }
   else
    ++i;

  // age the surviving atoms, then bound the active set by aggregation
  for( auto & el : f_aset )
   ++el.f_count;
  bound_active_set();
  }

 f_x->write( f_Block );
 return( status );
 }

/*--------------------------------------------------------------------------*/
/*---------------------- READING THE SOLUTION ------------------------------*/
/*--------------------------------------------------------------------------*/

bool FrankWolfeSolver::is_gradient( const std::vector< FunctionValue > & dir )
 const
{
 // the master may give the gradient itself, e.g., when all its weight is on
 // the current cut: it is told apart up to the round-off of the master
 if( dir.size() != f_grad.size() )
  return( false );
 double ng = 0 , nd = 0;
 for( Index i = 0 ; i < dir.size() ; ++i ) {
  ng = std::max( ng , double( std::abs( f_grad[ i ] ) ) );
  nd = std::max( nd , double( std::abs( dir[ i ] - f_grad[ i ] ) ) );
  }
 return( nd <= 1e-9 * std::max( ng , 1.0 ) );
 }

/*--------------------------------------------------------------------------*/

void FrankWolfeSolver::log_step( OFValue gamma ,
                                 const std::vector< FunctionValue > & from ,
                                 const std::vector< FunctionValue > & to )
{
 // the step is gamma ( from - to ) in the father Variable, and its cosine
 // with the previous one tells how much the iterates zig-zag; a null step
 // has no cosine, and it is not the previous one of the next step
 std::vector< FunctionValue > step( from.size() );
 double nn = 0 , np = 0 , dp = 0;
 for( Index i = 0 ; i < step.size() ; ++i ) {
  step[ i ] = gamma * ( from[ i ] - to[ i ] );
  nn += step[ i ] * step[ i ];
  }
 *f_log << "    step " << gamma << ", |d| " << std::sqrt( nn );
 if( nn > 0 ) {
  if( f_last_step.size() == step.size() ) {
   for( Index i = 0 ; i < step.size() ; ++i ) {
    np += f_last_step[ i ] * f_last_step[ i ];
    dp += f_last_step[ i ] * step[ i ];
    }
   *f_log << ", cos " << dp / std::sqrt( nn * np );
   }
  f_last_step = std::move( step );
  }
 *f_log << std::endl;
 }

/*--------------------------------------------------------------------------*/

Solver::OFValue FrankWolfeSolver::get_var_value( void ) { return( f_value ); }

/*--------------------------------------------------------------------------*/

Solver::OFValue FrankWolfeSolver::get_lb( void )
{
 return( f_max ? f_value : f_bound );
 }

/*--------------------------------------------------------------------------*/

Solver::OFValue FrankWolfeSolver::get_ub( void )
{
 return( f_max ? f_bound : f_value );
 }

/*--------------------------------------------------------------------------*/

bool FrankWolfeSolver::has_var_solution( void ) { return( f_has_sol ); }

/*--------------------------------------------------------------------------*/

void FrankWolfeSolver::get_var_solution( Configuration * solc )
{
 // write the current iterate x (the maintained convex combination) into the
 // father Block variables (which recurse into the sub-Block)

 if( f_x )
  f_x->write( f_Block );
 }

/*--------------------------------------------------------------------------*/
/*------------------------- DUAL SOLUTION ----------------------------------*/
/*--------------------------------------------------------------------------*/

bool FrankWolfeSolver::has_dual_solution( void )
{
 // true iff every sub-Block LMO is a CDASolver with a dual solution available

 if( v_sb.empty() )
  return( false );

 for( auto & d : v_sb ) {
  auto cda = dynamic_cast< CDASolver * >( d.lmo );
  if( ( ! cda ) || ( ! cda->has_dual_solution() ) )
   return( false );
  }

 return( true );
 }

/*--------------------------------------------------------------------------*/

void FrankWolfeSolver::get_dual_solution( Configuration * solc )
{
 // pure forwarding: at (exact) termination the LMO dual solutions are valid
 // Lagrangian multipliers for the overall problem

 for( auto & d : v_sb )
  if( auto cda = dynamic_cast< CDASolver * >( d.lmo ) )
   cda->get_dual_solution( solc );
 }

/*--------------------------------------------------------------------------*/
/*-------------------- End File FrankWolfeSolver.cpp -----------------------*/
/*--------------------------------------------------------------------------*/
