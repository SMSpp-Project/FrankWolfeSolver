/*--------------------------------------------------------------------------*/
/*---------------------------- File test.cpp -------------------------------*/
/*--------------------------------------------------------------------------*/
/** @file
 * Unit test of FrankWolfeSolver on Blocks of the core alone.
 *
 * The father is an AbstractBlock whose Objective is a separable quadratic
 * DQuadFunction over the ColVariable of its K sub-Block; each sub-Block is an
 * AbstractBlock with a BoxConstraint on each of its ColVariable, a linear
 * Objective, and a BoxSolver as its oracle. The whole problem is then
 *
 *     min sum_i a_i x_i^2 + ( b_i + c_i ) x_i   s.t.   l_i <= x_i <= u_i
 *
 * whose optimum is known in closed form, x_i being the unconstrained minimum
 * - ( b_i + c_i ) / ( 2 a_i ) projected on [ l_i , u_i ]. Every algorithm of
 * FrankWolfeSolver (vanilla, Away-step, Blended Pairwise), under both of its
 * bookkeeping modes (intCvxComb) and with the direction taken from the
 * gradient or from the two-piece bundle (intFWDirection), has to find that
 * value, and the bound it reports has to hold on both sides of it, also
 * when the step of the bundle direction has to pass the test of
 * dblFWAccept, with an eta of 0.5 and with one of 0.99, and with the
 * aggregate piece in place of the previous gradient, the correction of a
 * refused direction and the best bound found so far, and with the
 * primal-dual master, which on a box has to converge when a refused step
 * is done again with the gradient or corrected, and, when it is not taken,
 * never lowers its bound if the optimum is a vertex and is only held to
 * its bound otherwise; it has to refuse a sub-Block that is not a box. A
 * last case changes the costs of a sub-Block and solves again, which is
 * what a Solver attached to a Block has to survive.
 *
 * Two corners of the solver are in the instance on purpose: a coordinate
 * whose box is a single point, and a ColVariable of the father Objective that
 * the Objective of its sub-Block does not price, which FrankWolfeSolver adds
 * there with a zero cost to have somewhere to scatter the gradient, and takes
 * out again when it is unregistered.
 *
 * Another Solver registered to the father, which never computes, has to
 * receive nothing from a compute() of many iterations, which rewrites the
 * costs of all the sub-Block at each of them and sets them back at the end:
 * also when the father has a default channel of its own, which it has to
 * get back, and when the oracle of a sub-Block throws halfway, after which
 * the costs have to be the original ones and a new compute() has to find
 * the optimum.
 *
 * The oracles of the sub-Block may change their sub-Block while they run
 * (say, by adding the constraints that a :MILPSolver separates), each of
 * them issuing here 20 Modification at each call: one after the other and
 * in parallel on 3 threads, all those Modification have to reach the other
 * Solver of the father, none emptied with the channel that holds the
 * changes of the costs and none sent from two threads at once into a
 * GroupModification; and they have to reach the default channel the father
 * has, if any.
 *
 * A compute() that refuses to start, because of parameters that do not go
 * together or of an oracle that is not there, has to leave the Solver and
 * the father unlocked and still listening to the changes of the sub-Block,
 * so that they can be locked again and a change of the costs made
 * before the next compute() is seen by it.
 *
 * IntegralityBarrierSolver refuses a Block with a cone, in it or in a
 * sub-Block; its compute(), called while another thread holds the Solver,
 * waits for it, and the refusal leaves the Solver unlocked. It also waits
 * in compute() for a write lock of its Block that another thread holds,
 * returns kBlockLocked under one of another owner in its thread, and gives
 * the Block and itself back when it refuses a cone by an exception.
 *
 * The test needs nothing but the core, so that the CI of FrankWolfeSolver
 * builds this module alone.
 *
 * \author Donato Meoli \n
 *         Dipartimento di Informatica \n
 *         Universita' di Pisa \n
 */
/*--------------------------------------------------------------------------*/
/*------------------------------ INCLUDES ----------------------------------*/
/*--------------------------------------------------------------------------*/

#include <algorithm>
#include <atomic>
#include <chrono>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <memory>
#include <latch>
#include <random>
#include <stdexcept>
#include <string>
#include <thread>
#include <vector>

#include "AbstractBlock.h"
#include "BoxSolver.h"
#include "ConeConstraint.h"
#include "DQuadFunction.h"
#include "FakeSolver.h"
#include "FRealObjective.h"
#include "FrankWolfeSolver.h"
#include "FRowConstraint.h"
#include "IntegralityBarrierFunction.h"
#include "LinearFunction.h"
#include "OneVarConstraint.h"

/*--------------------------------------------------------------------------*/
/*-------------------------------- USING -----------------------------------*/
/*--------------------------------------------------------------------------*/

using namespace SMSpp_di_unipi_it;

/*--------------------------------------------------------------------------*/
/*------------------------------- DATA -------------------------------------*/
/*--------------------------------------------------------------------------*/

namespace {

const int K = 3;           // number of sub-Block
const int N = 6;           // number of ColVariable of each sub-Block
const double tol = 1e-6;   // relative accuracy asked of the value

// the corners: the box of this coordinate is a single point, and the
// Objective of its sub-Block does not price this other one
const int fixed_coord = 2;
const int unpriced_coord = N + N - 1;

/// the data of one ColVariable: bounds, father coefficients, sub-Block cost
struct Coord {
 double l , u , a , b , c;
 };

std::vector< Coord > data;  // K * N entries, sub-Block by sub-Block

/// the optimal value of the whole problem, in closed form
double optimum( void )
{
 double v = 0;
 for( const auto & d : data ) {
  const double x = std::clamp( - ( d.b + d.c ) / ( 2 * d.a ) , d.l , d.u );
  v += d.a * x * x + ( d.b + d.c ) * x;
  }
 return( v );
 }

/*--------------------------------------------------------------------------*/
/// the father Block, its K sub-Block and the Solver of each of them

/// a BoxSolver whose compute() throws once it has been called limit times

class ThrowingBoxSolver : public BoxSolver {
 public:
 int compute( bool changedvars = true ) override {
  if( ++calls > limit )
   throw( std::runtime_error( "ThrowingBoxSolver::compute: limit reached" ) );
  return( BoxSolver::compute( changedvars ) );
  }
 int calls = 0;
 int limit = 1 << 30;
 };

AbstractBlock * build( std::vector< LinearFunction * > & costs ,
                       Solver * first = nullptr )
{
 auto father = new AbstractBlock();
 DQuadFunction::v_coeff_triple triples;
 triples.reserve( K * N );

 for( int j = 0 ; j < K ; ++j ) {
  auto sb = new AbstractBlock( father );

  auto x = new std::vector< ColVariable >( N );
  sb->add_static_variable( *x , "x" );

  auto box = new std::vector< BoxConstraint >( N );
  LinearFunction::v_coeff_pair pairs;
  for( int i = 0 ; i < N ; ++i ) {
   const auto & d = data[ j * N + i ];
   ( *box )[ i ].set_variable( & ( *x )[ i ] );
   ( *box )[ i ].set_lhs( d.l );
   ( *box )[ i ].set_rhs( d.u );
   if( j * N + i != unpriced_coord )
    pairs.emplace_back( & ( *x )[ i ] , d.c );
   triples.emplace_back( & ( *x )[ i ] , d.b , d.a );
   }
  sb->add_static_constraint( *box , "box" );

  auto lf = new LinearFunction( std::move( pairs ) );
  costs.push_back( lf );
  auto obj = new FRealObjective( sb , lf );
  obj->set_sense( Objective::eMin , eNoMod );
  sb->set_objective( obj );

  sb->register_Solver( ( first && ( j == 0 ) ) ?
                       first : Solver::new_Solver( "BoxSolver" ) );
  father->add_nested_Block( sb );
  }

 auto obj = new FRealObjective( father ,
                                new DQuadFunction( std::move( triples ) ) );
 obj->set_sense( Objective::eMin , eNoMod );
 father->set_objective( obj );

 return( father );
 }

/*--------------------------------------------------------------------------*/
/// the parameters of one run of FrankWolfeSolver

struct Case {
 std::string name;
 int algorithm , cvx_comb , direction;
 double accept = 0;       // dblFWAccept, 0 taking every direction
 int on_reject = 0;       // intFWOnReject, 1 correcting a refused direction,
                          // 2 not taking a refused step (eDirPrimalDual)
 int best = 0;            // intFWBestLB, 1 testing against the best bound
 };

void set_par( Solver * s , const std::string & name , int value )
{
 s->set_par( s->int_par_str2idx( name ) , value );
 }

void set_par( Solver * s , const std::string & name , double value )
{
 s->set_par( s->dbl_par_str2idx( name ) , value );
 }

/*--------------------------------------------------------------------------*/
/// solves and checks the value and the bound against the closed form

bool check( Solver * fw , const std::string & name )
{
 const double opt = optimum();
 const int status = fw->compute( false );
 const double value = fw->get_var_value();
 const double lb = fw->get_lb();
 const double ub = fw->get_ub();
 const double scale = std::max( 1.0 , std::abs( opt ) );

 // the value within the accuracy asked, and a bound that holds, i.e. the
 // lower one below the optimum and the upper one above it, up to that same
 // accuracy
 const bool ok = ( status >= Solver::kOK ) && ( status < Solver::kError ) &&
                 ( std::abs( value - opt ) <= tol * scale ) &&
                 ( lb <= opt + tol * scale ) && ( ub >= opt - tol * scale );

 std::cout << std::left << std::setw( 34 ) << name << std::right
           << std::scientific << std::setprecision( 9 )
           << " value " << value << " optimum " << opt
           << " lb " << lb << " status " << status
           << ( ok ? "  OK" : "  KO" ) << std::endl;
 return( ok );
 }

/*--------------------------------------------------------------------------*/
/// the linear coefficients of the sub-Block Objectives

std::vector< double > coefficients( const std::vector< LinearFunction * > & c )
{
 std::vector< double > v;
 for( auto lf : c )
  for( Block::Index i = 0 ; i < lf->get_num_active_var() ; ++i )
   v.push_back( lf->get_coefficient( i ) );
 return( v );
 }

/*--------------------------------------------------------------------------*/
/// what the other Solver of the father receives while FrankWolfeSolver runs

bool check_other_solver( void )
{
 bool ok = true;
 auto report = [ & ]( bool cond , const std::string & what ) {
  std::cout << std::left << std::setw( 60 ) << what
            << ( cond ? "  OK" : "  KO" ) << std::endl;
  ok &= cond;
  };

 std::vector< LinearFunction * > costs;
 auto thrower = new ThrowingBoxSolver();
 auto father = build( costs , thrower );
 auto fw = Solver::new_Solver( "FrankWolfeSolver" );
 father->register_Solver( fw );
 auto other = new FakeSolver();
 father->register_Solver( other );
 auto & mods = other->get_Modification_list();

 // vanilla with the gradient converges slowly, i.e., many iterations
 set_par( fw , "intLMOObj" , 2 );
 set_par( fw , "intAlgorithm" , 0 );
 set_par( fw , "intCvxComb" , 1 );
 set_par( fw , "intFWDirection" , 0 );
 set_par( fw , "intMaxIter" , 200000 );
 set_par( fw , "dblRelAcc" , 1e-10 );

 // the Variable FrankWolfeSolver adds to a sub-Block Objective when it is
 // registered are a real change, which the other Solver has already seen
 mods.clear();
 const auto c_before = coefficients( costs );

 ok &= check( fw , "with another Solver on the father" );
 const int iters = thrower->calls;
 report( iters > 100 , "  it took " + std::to_string( iters ) +
         " iterations" );
 report( mods.empty() , "  the other Solver has queued " +
         std::to_string( mods.size() ) + " Modification" );
 report( coefficients( costs ) == c_before , "  the costs are the original" );
 report( father->get_default_channel() == 0 ,
         "  the father has its default channel back" );

 // a default channel of the father set by someone else is given back, and
 // nothing is sent to it
 const auto ch = father->open_channel();
 father->set_default_channel( ch );
 mods.clear();
 ok &= check( fw , "with a default channel of the father" );
 report( father->get_default_channel() == ch ,
         "  the father has its default channel back" );
 father->close_channel( ch );
 bool empty = mods.size() <= 1;
 if( ! mods.empty() ) {
  auto gm = std::dynamic_pointer_cast< GroupModification >( mods.front() );
  empty &= gm && gm->sub_Modifications().empty();
  }
 report( empty , "  nothing was sent to it" );

 // a real change of the costs reaches the other Solver, and FrankWolfeSolver
 for( int i = 0 ; i < N ; ++i ) {
  data[ i ].c = - data[ i ].c;
  costs[ 0 ]->modify_coefficient( i , data[ i ].c );
  }
 report( ! mods.empty() , "  a change of the costs reaches the other Solver" );

 // the oracle of sub-Block 0 throws halfway: the exception comes out, the
 // costs are the original ones, nothing reached the other Solver, and the
 // next compute() finds the optimum
 mods.clear();
 const auto c_throw = coefficients( costs );
 thrower->calls = 0;
 thrower->limit = 5;
 bool threw = false;
 try {
  fw->compute( false );
  }
 catch( std::runtime_error & ) {
  threw = true;
  }
 report( threw , "  the exception of the oracle comes out of compute()" );
 report( mods.empty() , "  after it the other Solver has queued " +
         std::to_string( mods.size() ) + " Modification" );
 report( coefficients( costs ) == c_throw , "  after it the costs are the "
         "original" );
 report( father->get_default_channel() == 0 ,
         "  after it the father has its default channel back" );
 thrower->limit = 1 << 30;
 ok &= check( fw , "after the exception" );
 report( mods.empty() , "  the other Solver has queued " +
         std::to_string( mods.size() ) + " Modification" );

 // undo the change of the costs for the cases that may follow
 for( int i = 0 ; i < N ; ++i )
  data[ i ].c = - data[ i ].c;

 father->unregister_Solver( other );
 delete other;
 father->unregister_Solver( fw );
 delete fw;
 for( auto sb : father->get_nested_Blocks() ) {
  auto s = sb->get_registered_solvers().front();
  sb->unregister_Solver( s );
  delete s;
  }
 delete father;
 return( ok );
 }

/*--------------------------------------------------------------------------*/
/// a Modification of a sub-Block that an oracle issues while it runs

class LMOMod : public Modification {
 public:
 explicit LMOMod( Block * blck ) : f_blck( blck ) {}
 [[nodiscard]] Block * get_Block( void ) const override { return( f_blck ); }
 void print( std::ostream & output ) const override { output << "LMOMod"; }
 private:
 Block * f_blck;
 };

/// a BoxSolver that issues n_mod LMOMod of its Block at each compute()

class ModifyingBoxSolver : public BoxSolver {
 public:
 int compute( bool changedvars = true ) override {
  ++calls;
  for( int m = 0 ; m < n_mod ; ++m )
   f_Block->add_Modification( std::make_shared< LMOMod >( f_Block ) );
  return( BoxSolver::compute( changedvars ) );
  }
 int calls = 0;
 static constexpr int n_mod = 20;
 };

/*--------------------------------------------------------------------------*/
/// the LMOMod in a list of Modification, also inside the GroupModification

std::size_t count_lmo( const Lst_sp_Mod & l )
{
 std::size_t n = 0;
 for( const auto & m : l )
  if( std::dynamic_pointer_cast< LMOMod >( m ) )
   ++n;
  else
   if( auto gm = std::dynamic_pointer_cast< GroupModification >( m ) )
    n += count_lmo( gm->sub_Modifications() );
 return( n );
 }

/// the Modification the oracles issue while they run, on threads threads

bool check_lmo_modifications( int threads )
{
 bool ok = true;
 const std::string on = threads > 1 ? "in parallel" : "one after the other";
 auto report = [ & ]( bool cond , const std::string & what ) {
  std::cout << std::left << std::setw( 60 ) << what
            << ( cond ? "  OK" : "  KO" ) << std::endl;
  ok &= cond;
  };

 std::vector< LinearFunction * > costs;
 auto father = build( costs );

 // each sub-Block gets an oracle that changes it while it runs
 std::vector< ModifyingBoxSolver * > lmos;
 for( auto sb : father->get_nested_Blocks() ) {
  auto s = sb->get_registered_solvers().front();
  sb->unregister_Solver( s );
  delete s;
  lmos.push_back( new ModifyingBoxSolver() );
  sb->register_Solver( lmos.back() );
  }

 auto fw = Solver::new_Solver( "FrankWolfeSolver" );
 father->register_Solver( fw );
 auto other = new FakeSolver();
 father->register_Solver( other );
 auto & mods = other->get_Modification_list();

 set_par( fw , "intLMOObj" , 2 );
 set_par( fw , "intAlgorithm" , 0 );
 set_par( fw , "intCvxComb" , 1 );
 set_par( fw , "intFWDirection" , 0 );
 set_par( fw , "intMaxIter" , 2000 );
 set_par( fw , "dblRelAcc" , 1e-10 );
 set_par( fw , "intMaxThread" , threads );

 auto issued = [ & ]() {
  std::size_t n = 0;
  for( auto s : lmos )
   n += std::size_t( s->calls ) * ModifyingBoxSolver::n_mod;
  return( n );
  };

 // a few compute(), each of many iterations
 for( int r = 0 ; r < 5 ; ++r ) {
  mods.clear();
  for( auto s : lmos )
   s->calls = 0;
  fw->compute( false );
  const auto n = count_lmo( mods );
  report( ( n == issued() ) && ( n > 0 ) , "  " + on + ", the other Solver "
          "has " + std::to_string( n ) + " of " + std::to_string( issued() ) );
  }
 report( father->get_default_channel() == 0 ,
         "  the father has its default channel back" );
 bool sb_back = true;
 for( auto sb : father->get_nested_Blocks() )
  sb_back &= ( sb->get_default_channel() == 0 );
 report( sb_back , "  the sub-Block have their default channel back" );

 // with a default channel of the father, they all go into it
 const auto ch = father->open_channel();
 father->set_default_channel( ch );
 mods.clear();
 for( auto s : lmos )
  s->calls = 0;
 fw->compute( false );
 report( father->get_default_channel() == ch ,
         "  the father has its default channel back" );
 const auto before_close = count_lmo( mods );
 father->close_channel( ch );
 const auto in_ch = count_lmo( mods );
 report( ( before_close == 0 ) && ( in_ch == issued() ) && ( in_ch > 0 ) ,
         "  in its default channel " + std::to_string( in_ch ) + " of " +
         std::to_string( issued() ) );

 father->unregister_Solver( other );
 delete other;
 father->unregister_Solver( fw );
 delete fw;
 for( auto sb : father->get_nested_Blocks() ) {
  auto s = sb->get_registered_solvers().front();
  sb->unregister_Solver( s );
  delete s;
  }
 delete father;
 return( ok );
 }

/*--------------------------------------------------------------------------*/
/// a compute() that throws before it starts leaves nothing locked behind

bool check_refusals( void )
{
 bool ok = true;
 auto report = [ & ]( bool cond , const std::string & what ) {
  std::cout << std::left << std::setw( 60 ) << what
            << ( cond ? "  OK" : "  KO" ) << std::endl;
  ok &= cond;
  };

 std::vector< LinearFunction * > costs;
 auto father = build( costs );
 auto fw = Solver::new_Solver( "FrankWolfeSolver" );
 father->register_Solver( fw );

 set_par( fw , "intLMOObj" , 2 );
 set_par( fw , "intAlgorithm" , 2 );
 set_par( fw , "intCvxComb" , 1 );
 set_par( fw , "intFWDirection" , 0 );
 set_par( fw , "intMaxIter" , 200000 );
 set_par( fw , "dblRelAcc" , 1e-10 );

 // each refusal is tried with a change of the costs of the first sub-Block
 // made after it, which the next compute() has to see
 struct Refusal {
  std::string name , par;
  int bad , good;
  };
 const std::vector< Refusal > refusals = {
  // eInitBlock goes with the vanilla algorithm only
  { "intInitPoint eInitBlock with BPCG" , "intInitPoint" , 1 , 0 } ,
  // the sub-Block have one Solver each, at index 0
  { "intLMOSlvr past the Solver of the sub-Block" , "intLMOSlvr" , 3 , 0 } ,
  // eDirPrimalDual goes with the vanilla algorithm only
  { "intFWDirection eDirPrimalDual with BPCG" , "intFWDirection" , 4 , 0 } };

 for( const auto & r : refusals ) {
  set_par( fw , r.par , r.bad );
  bool threw = false;
  try {
   fw->compute( false );
   }
  catch( std::exception & ) {
   threw = true;
   }
  report( threw , r.name + ": compute() throws" );

  // the mutex of the Solver is tried from another thread, being recursive
  // and given to this one anyway; the father has no owner, a lock() from
  // another owner waiting forever on one left behind
  bool solver_free = false;
  std::thread t( [ & ]() {
   if( ( solver_free = fw->try_lock() ) )
    fw->unlock();
   } );
  t.join();
  report( solver_free , "  after it the Solver is not locked" );
  report( father->is_owned_by( nullptr ) ,
          "  after it the father is not locked" );

  set_par( fw , r.par , r.good );
  for( int i = 0 ; i < N ; ++i ) {
   data[ i ].c = - data[ i ].c;
   costs[ 0 ]->modify_coefficient( i , data[ i ].c );
   }
  ok &= check( fw , "  after it, costs changed" );
  }

 // the costs are the original ones again, the number of changes being even
 father->unregister_Solver( fw );
 delete fw;
 for( auto sb : father->get_nested_Blocks() ) {
  auto s = sb->get_registered_solvers().front();
  sb->unregister_Solver( s );
  delete s;
  }
 delete father;
 return( ok );
 }

/*--------------------------------------------------------------------------*/
/// the starting point eInitBlock takes and the step LSFixed takes: one
/// iteration from a known point is ( 1 - gamma ) x0 + gamma v, v being the
/// vertex of the box the oracle gives with the gradient at x0

bool check_fixed_step( void )
{
 bool ok = true;
 auto report = [ & ]( bool cond , const std::string & what ) {
  std::cout << std::left << std::setw( 60 ) << what
            << ( cond ? "  OK" : "  KO" ) << std::endl;
  ok &= cond;
  };

 std::vector< LinearFunction * > costs;
 auto father = build( costs );
 auto fw = Solver::new_Solver( "FrankWolfeSolver" );
 father->register_Solver( fw );
 set_par( fw , "intLMOObj" , 2 );
 set_par( fw , "intAlgorithm" , 0 );
 set_par( fw , "intLineSearch" , int( FrankWolfeSolver::LSFixed ) );
 set_par( fw , "dblFWStep" , 0.5 );
 set_par( fw , "intInitPoint" , int( FrankWolfeSolver::eInitBlock ) );
 set_par( fw , "intMaxIter" , 1 );

 // x0 in the middle of each box, and the vertex the gradient of the father
 // plus the sub-Block cost picks there
 std::vector< double > expected( K * N );
 for( int j = 0 ; j < K ; ++j ) {
  auto x = father->get_nested_Blocks()[ j ]->get_static_variable_v<
					     ColVariable >( "x" );
  for( int i = 0 ; i < N ; ++i ) {
   const auto & d = data[ j * N + i ];
   const double x0 = ( d.l + d.u ) / 2;
   ( *x )[ i ].set_value( x0 );
   const double c = ( j * N + i == unpriced_coord ) ? 0 : d.c;
   const double g = 2 * d.a * x0 + d.b + c;
   const double v = g > 0 ? d.l : d.u;
   expected[ j * N + i ] = 0.5 * x0 + 0.5 * v;
   }
  }
 fw->compute( false );
 fw->get_var_solution();
 double err = 0;
 for( int j = 0 ; j < K ; ++j ) {
  auto x = father->get_nested_Blocks()[ j ]->get_static_variable_v<
					     ColVariable >( "x" );
  for( int i = 0 ; i < N ; ++i )
   err = std::max( err , std::abs( ( *x )[ i ].get_value() -
				   expected[ j * N + i ] ) );
  }
 report( err < 1e-12 , "eInitBlock and LSFixed: one step from x0, error " +
	 std::to_string( err ) );

 // the parameters are what was set, and the wrong values are refused
 report( ( fw->get_int_par( fw->int_par_str2idx( "intInitPoint" ) ) ==
	   FrankWolfeSolver::eInitBlock ) &&
	 ( fw->get_dbl_par( fw->dbl_par_str2idx( "dblFWStep" ) ) == 0.5 ) ,
	 "intInitPoint and dblFWStep read back" );
 bool threw = false;
 try { set_par( fw , "dblFWStep" , 0.0 ); }
 catch( std::invalid_argument & ) { threw = true; }
 report( threw , "dblFWStep 0 is refused" );
 threw = false;
 try { set_par( fw , "intInitPoint" , 2 ); }
 catch( std::invalid_argument & ) { threw = true; }
 report( threw , "intInitPoint 2 is refused" );
 // dblFWAccept is a fraction in [ 0 , 1 ): 1 and what is out are refused,
 // and what is refused leaves the value that was there
 set_par( fw , "dblFWAccept" , 0.25 );
 for( double bad : { 1.0 , -0.5 , 2.0 } ) {
  threw = false;
  try { set_par( fw , "dblFWAccept" , bad ); }
  catch( std::invalid_argument & ) { threw = true; }
  report( threw , "dblFWAccept " + std::to_string( bad ) + " is refused" );
  }
 report( fw->get_dbl_par( fw->dbl_par_str2idx( "dblFWAccept" ) ) == 0.25 ,
         "dblFWAccept read back after the refusals" );
 // the integer parameters of the bundle directions refuse what is out
 for( auto [ name , bad ] : std::vector< std::pair< std::string , int > >{
       { "intFWDirection" , 5 } , { "intFWDirection" , -1 } ,
       { "intFWOnReject" , 3 } , { "intFWBestLB" , 2 } ,
       { "intFWCutPolicy" , 2 } , { "intFWCutPool" , -1 } } ) {
  threw = false;
  try { set_par( fw , name , bad ); }
  catch( std::invalid_argument & ) { threw = true; }
  report( threw , name + " " + std::to_string( bad ) + " is refused" );
  }
 set_par( fw , "dblFWAccept" , 0.0 );
 set_par( fw , "intAlgorithm" , 1 );
 threw = false;
 try { fw->compute( false ); }
 catch( std::invalid_argument & ) { threw = true; }
 report( threw , "eInitBlock with the active set is refused" );

 father->unregister_Solver( fw );
 delete fw;
 for( auto sb : father->get_nested_Blocks() ) {
  auto s = sb->get_registered_solvers().front();
  sb->unregister_Solver( s );
  delete s;
  }
 delete father;
 return( ok );
 }

/*--------------------------------------------------------------------------*/
/// eDirPrimalDual: its bound holds, it converges and its bound never goes
/// down when the optimum is a vertex, and a sub-Block that is neither a
/// ball nor a box is refused

bool check_primal_dual( void )
{
 bool ok = true;
 auto report = [ & ]( bool cond , const std::string & what ) {
  std::cout << std::left << std::setw( 60 ) << what
            << ( cond ? "  OK" : "  KO" ) << std::endl;
  ok &= cond;
  };

 // a father with the given parameters, its bound at the start of each
 // trial, i.e. the one of the previous trial, read by an event
 using TCI = ThinComputeInterface;
 // the value is held to the optimum only if converge is true, and with
 // centre true the iterates start from the centre of the boxes
 auto run = [ & ]( const Case & c , std::vector< double > & lb ,
		   int maxiter , double & value , double & bound ,
		   bool converge , bool centre ) {
  std::vector< LinearFunction * > costs;
  auto father = build( costs );
  auto fw = Solver::new_Solver( "FrankWolfeSolver" );
  father->register_Solver( fw );
  set_par( fw , "intLMOObj" , 2 );
  set_par( fw , "intAlgorithm" , 0 );
  set_par( fw , "intCvxComb" , c.cvx_comb );
  set_par( fw , "intFWDirection" , c.direction );
  set_par( fw , "dblFWAccept" , c.accept );
  set_par( fw , "intFWOnReject" , c.on_reject );
  set_par( fw , "intFWBestLB" , c.best );
  set_par( fw , "intMaxIter" , maxiter );
  set_par( fw , "dblRelAcc" , 1e-10 );
  set_par( fw , "intEverykIt" , 1 );
  if( centre ) {
   set_par( fw , "intInitPoint" , int( FrankWolfeSolver::eInitBlock ) );
   for( int j = 0 ; j < K ; ++j ) {
    auto x = father->get_nested_Blocks()[ j ]->get_static_variable_v<
					       ColVariable >( "x" );
    for( int i = 0 ; i < N ; ++i ) {
     const auto & d = data[ j * N + i ];
     ( *x )[ i ].set_value( ( d.l + d.u ) / 2 );
     }
    }
   }
  lb.clear();
  const auto id = fw->set_event_handler( TCI::eEverykIteration , [ & ]() {
   lb.push_back( fw->get_lb() );
   return( TCI::eContinue ); } );
  bool good = true;
  if( converge )
   good = check( fw , c.name );
  else
   fw->compute( false );
  value = fw->get_var_value();
  bound = fw->get_lb();
  fw->reset_event_handler( TCI::eEverykIteration , id );
  father->unregister_Solver( fw );
  delete fw;
  for( auto b : father->get_nested_Blocks() ) {
   auto s = b->get_registered_solvers().front();
   b->unregister_Solver( s );
   delete s;
   }
  delete father;
  return( good );
  };

 // the largest decrease of the bound from a trial to the next
 auto drop = []( const std::vector< double > & lb ) {
  double d = 0;
  for( std::size_t k = 2 ; k < lb.size() ; ++k )
   d = std::max( d , lb[ k - 1 ] - lb[ k ] );
  return( d ); };

 std::vector< double > lb;
 double value , bound;

 /* On a box the growth of the linear function of the aggregate away from
  * its vertex is 2 | a_i | / ( u_i - l_i ) along each coordinate, which
  * vanishes where the gradient of the problem does at the optimum, i.e.
  * where the optimal coordinate is inside its interval: there the master
  * keeps close to the aggregate and many steps are refused. With the data
  * of main() some coordinates are inside: a refused step done again with
  * the gradient has to converge, one not taken (eRejStay) is only held to
  * the bound it gives. */

 const double opt = optimum();
 const double scale = std::max( 1.0 , std::abs( opt ) );
 ok &= run( { "primal-dual, eta 0.5, inner optimum" , 0 , 1 , 4 , 0.5 } ,
	    lb , 200000 , value , bound , true , false );
 ok &= run( { "primal-dual, corrected, inner optimum" , 0 , 1 , 4 , 0.5 ,
	      1 } , lb , 200000 , value , bound , true , false );
 run( { "primal-dual, step not taken, inner optimum" , 0 , 1 , 4 , 0.5 ,
	2 } , lb , 2000 , value , bound , false , false );
 report( ( bound <= opt + tol * scale ) && ( value >= opt - tol * scale ) ,
	 "primal-dual, step not taken, inner optimum: the value and the "
	 "bound hold" );

 /* With every optimal coordinate at a vertex of its box, a margin of 1 away
  * from the unconstrained minimum, the gradient at the optimum is far from
  * 0 on all of them, and the growth constants have a positive minimum: the
  * method has to converge and, a refused step not being taken, its bound
  * has never to go down, whatever the test, with the best bound and on the
  * objective at x. The father being
  * separable, the oracle gives the optimal vertex at once, and the line
  * search stops short of it only from a point inside: the iterates start
  * from the centre of the boxes. A step that reaches the vertex ends the
  * run at the second trial, as it does where the multiply and the add of
  * the line search are fused (e.g., on aarch64), so that two trials are
  * enough for the bound to be checked. */

 const auto saved = data;
 for( std::size_t i = 0 ; i < data.size() ; ++i ) {
  auto & d = data[ i ];
  const double target = ( i % 2 ) ? d.u + 1 : d.l - 1;
  d.b = - 2 * d.a * target - d.c;
  }
 const double vopt = optimum();
 const double vscale = std::max( 1.0 , std::abs( vopt ) );
 for( const Case & c : { Case{ "primal-dual, eta 0.5, vertex" , 0 , 1 , 4 ,
			       0.5 , 2 } ,
			 Case{ "primal-dual, eta 0.99, vertex" , 0 , 1 , 4 ,
			       0.99 , 2 } ,
			 Case{ "primal-dual, best bound, vertex" , 0 , 1 , 4 ,
			       0.5 , 2 , 1 } ,
			 Case{ "primal-dual, objective at x, vertex" , 0 , 0 ,
			       4 , 0.5 , 2 } } ) {
  ok &= run( c , lb , 200000 , value , bound , true , true );
  report( ( lb.size() >= 2 ) && ( drop( lb ) <= 1e-9 * vscale ) ,
	  "  the bound never goes down, in " + std::to_string( lb.size() ) +
	  " trials" );
  }
 data = saved;

 // a row on two coordinates of the first sub-Block makes it a polytope that
 // is not a box: compute() refuses it and leaves nothing locked
 std::vector< LinearFunction * > costs;
 auto father = build( costs );
 auto fw = Solver::new_Solver( "FrankWolfeSolver" );
 father->register_Solver( fw );
 set_par( fw , "intLMOObj" , 2 );
 set_par( fw , "intAlgorithm" , 0 );
 set_par( fw , "intFWDirection" , int( FrankWolfeSolver::eDirPrimalDual ) );
 auto sb = static_cast< AbstractBlock * >( father->get_nested_Blocks()[ 0 ] );
 auto x = sb->get_static_variable_v< ColVariable >( "x" );
 auto row = new FRowConstraint( nullptr , - Inf< double >() , 100 ,
		  new LinearFunction( { { & ( *x )[ 0 ] , 1 } ,
					{ & ( *x )[ 1 ] , 1 } } ) );
 sb->add_static_constraint( *row , "row" );
 bool threw = false;
 try { fw->compute( false ); }
 catch( std::invalid_argument & ) { threw = true; }
 report( threw , "eDirPrimalDual on a sub-Block that is not a box is "
	 "refused" );
 bool solver_free = false;
 std::thread t( [ & ]() {
  if( ( solver_free = fw->try_lock() ) )
   fw->unlock();
  } );
 t.join();
 report( solver_free && father->is_owned_by( nullptr ) ,
	 "  after it neither the Solver nor the father is locked" );

 father->unregister_Solver( fw );
 delete fw;
 for( auto b : father->get_nested_Blocks() ) {
  auto s = b->get_registered_solvers().front();
  b->unregister_Solver( s );
  delete s;
  }
 delete father;      // with the row, which it owns as the boxes
 return( ok );
 }

/*--------------------------------------------------------------------------*/
/// the IntegralityBarrierFunction of a small Block against finite
/// differences, in x and in y, and its rows

bool check_barrier_function( void )
{
 bool ok = true;
 auto report = [ & ]( bool cond , const std::string & what ) {
  std::cout << std::left << std::setw( 60 ) << what
            << ( cond ? "  OK" : "  KO" ) << std::endl;
  ok &= cond;
  };

 bool threw = false;

 // 5 variables, the first 4 integer in [ 0 , 2 ], the last continuous in
 // [ 0 , 1 ]; rows with lhs only, rhs only, both (a range), an equality
 const int n = 5;
 AbstractBlock b;
 auto x = new std::vector< ColVariable >( n );
 for( int i = 0 ; i < 4 ; ++i )
  ( *x )[ i ].set_type( ColVariable::kInteger );
 b.add_static_variable( *x , "x" );
 auto box = new std::vector< BoxConstraint >( n );
 for( int i = 0 ; i < n ; ++i ) {
  ( *box )[ i ].set_variable( & ( *x )[ i ] );
  ( *box )[ i ].set_lhs( 0 );
  ( *box )[ i ].set_rhs( i < 4 ? 2 : 1 );
  }
 b.add_static_constraint( *box , "box" );

 auto rows = new std::vector< FRowConstraint >( 4 );
 auto row = [ & ]( int r , std::vector< double > a , double lhs ,
		   double rhs ) {
  LinearFunction::v_coeff_pair cp;
  for( int i = 0 ; i < n ; ++i )
   if( a[ i ] != 0 )
    cp.emplace_back( & ( *x )[ i ] , a[ i ] );
  ( *rows )[ r ].set_function( new LinearFunction( std::move( cp ) ) );
  ( *rows )[ r ].set_lhs( lhs );
  ( *rows )[ r ].set_rhs( rhs );
  };
 const double INF = Inf< double >();
 row( 0 , { 1 , 1 , 0 , 0 , 1 } , 1 , INF );         // x0 + x1 + x4 >= 1
 row( 1 , { 0 , 1 , -2 , 1 , 0 } , - INF , 2 );      // x1 - 2 x2 + x3 <= 2
 row( 2 , { 1 , 0 , 1 , 1 , 0.5 } , 1 , 5 );         // a range
 row( 3 , { 1 , -1 , 0 , 0 , 0 } , 0 , 0 );          // an equality
 b.add_static_constraint( *rows , "rows" );

 for( int form : { int( IntegralityBarrierFunction::ePsiPlain ) ,
		  int( IntegralityBarrierFunction::ePsiSqrt ) } ) {
 const std::string name = form ? "psi with the square root: " : "";
 IntegralityBarrierFunction f( 1e-6 );
 f.build( & b );
 f.set_psi( form );
 report( ( f.get_num_active_var() == Block::Index( n ) ) &&
	 ( f.get_rows().size() == 4 ) ,
	 name + "the barrier has 4 rows" );

 // a point well inside the polyhedron (the equality aside), and y in
 // [ 0 , 1 ] with a 0
 const std::vector< double > x0 = { 0.7 , 1.3 , 0.4 , 0.9 , 0.35 };
 for( int i = 0 ; i < n ; ++i )
  ( *x )[ i ].set_value( x0[ i ] );
 f.set_y( { 0.8 , 0 , 0.5 , 1 } );
 f.compute();
 std::vector< double > g( n );
 f.get_linearization_coefficients( g.data() );

 const double h = 1e-6;
 double err = 0;
 for( int i = 0 ; i < n ; ++i ) {
  ( *x )[ i ].set_value( x0[ i ] + h );
  f.compute();
  const double fp = f.get_value();
  ( *x )[ i ].set_value( x0[ i ] - h );
  f.compute();
  const double fm = f.get_value();
  ( *x )[ i ].set_value( x0[ i ] );
  const double fd = ( fp - fm ) / ( 2 * h );
  err = std::max( err , std::abs( fd - g[ i ] ) /
		  std::max( 1.0 , std::abs( g[ i ] ) ) );
  }
 report( err < 1e-5 , name + "gradient in x, error " +
	 std::to_string( err ) );

 // the gradient in y
 f.compute();
 std::vector< double > gy;
 f.get_y_gradient( gy );
 const auto y0 = f.get_y();
 double erry = 0;
 for( Block::Index k = 0 ; k < y0.size() ; ++k ) {
  auto yp = y0 , ym = y0;
  yp[ k ] += h;
  ym[ k ] = std::max( ym[ k ] - h , 0.0 );
  f.set_y( std::vector< double >( yp ) );
  f.compute();
  const double fp = f.get_value();
  f.set_y( std::vector< double >( ym ) );
  f.compute();
  const double fm = f.get_value();
  const double fd = ( fp - fm ) / ( yp[ k ] - ym[ k ] );
  erry = std::max( erry , std::abs( fd - gy[ k ] ) /
		   std::max( 1.0 , std::abs( gy[ k ] ) ) );
  }
 f.set_y( std::vector< double >( y0 ) );
 report( erry < 1e-5 , name + "gradient in y, error " +
	 std::to_string( erry ) );

 // an integer point: the penalty vanishes, whatever the barrier
 for( int i = 0 ; i < n ; ++i )
  ( *x )[ i ].set_value( i < 4 ? 1 : 0.5 );
 f.compute();
 report( f.get_value() < 1e-12 , name + "the value at an integer point is "
	 + std::to_string( f.get_value() ) );

 threw = false;
 try { f.set_y( { 1 , 1 } ); }
 catch( std::invalid_argument & ) { threw = true; }
 report( threw , "set_y with the wrong number of exponents is refused" );
 threw = false;
 try { f.set_y( { 1 , -1 , 1 , 1 } ); }
 catch( std::invalid_argument & ) { threw = true; }
 report( threw , "a negative exponent is refused" );
 threw = false;
 try { f.set_psi( 2 ); }
 catch( std::invalid_argument & ) { threw = true; }
 report( threw , "an unknown form of psi is refused" );
 }

 b.reset_static_constraints();
 b.reset_static_variables();
 delete rows;
 delete box;
 delete x;
 return( ok );
 }

/*--------------------------------------------------------------------------*/
/// IntegralityBarrierSolver refuses a Block with a cone, in it or in a
/// sub-Block, naming the cone: the copy its oracle works on would hold the
/// group empty [see AbstractBlock::mirror()]

bool check_ibs_refuses_cones( void )
{
 bool ok = true;
 auto report = [ & ]( bool cond , const std::string & what ) {
  std::cout << std::left << std::setw( 60 ) << what
            << ( cond ? "  OK" : "  KO" ) << std::endl;
  ok &= cond;
  };

 // x0 integer and x1 in [ -1 , 1 ], x0 >= | x1 | as a second-order cone,
 // min x0
 auto fill = []( AbstractBlock * b ) {
  auto x = new std::vector< ColVariable >( 2 );
  ( *x )[ 0 ].set_type( ColVariable::kInteger );
  b->add_static_variable( *x , "x" );
  auto box = new std::vector< BoxConstraint >( 2 );
  for( int i = 0 ; i < 2 ; ++i ) {
   ( *box )[ i ].set_variable( & ( *x )[ i ] );
   ( *box )[ i ].set_lhs( -1 );
   ( *box )[ i ].set_rhs( 1 );
   }
  b->add_static_constraint( *box , "box" );
  auto soc = new std::vector< SOConeConstraint >( 1 );
  ( *soc )[ 0 ].set_affine_map( { & ( *x )[ 0 ] , & ( *x )[ 1 ] } ,
				{ { 0 , 0 , 1 } , { 1 , 1 , 1 } } , 2 , {} ,
				eNoMod );
  b->add_static_constraint( *soc , "soc" );
  LinearFunction::v_coeff_pair cost = { { & ( *x )[ 0 ] , 1 } };
  auto obj = new FRealObjective( b , new LinearFunction( std::move( cost ) ) );
  obj->set_sense( Objective::eMin , eNoMod );
  b->set_objective( obj );
  };

 auto refused = [ & ]( Block * b , const std::string & what ) {
  auto ibs = Solver::new_Solver( "IntegralityBarrierSolver" );
  b->register_Solver( ibs );
  // the refusal comes before the file is read
  ibs->set_par( ibs->str_par_str2idx( "strLMOBSCfg" ) ,
		std::string( "LMOBSCfg.txt" ) );
  // compute() is called by another thread while this one holds the
  // Solver, so it waits until it is given back, and once it throws the
  // Solver is free again
  std::string msg;
  std::atomic< bool > done = false;
  ibs->lock();
  std::thread t( [ & ]() {
   try {
    ibs->compute( false );
    }
   catch( std::invalid_argument & e ) {
    msg = e.what();
    }
   done = true;
   } );
  std::this_thread::sleep_for( std::chrono::milliseconds( 200 ) );
  const bool waited = ! done;
  ibs->unlock();
  t.join();
  report( waited , what + ": compute() waits for the Solver" );
  report( msg.find( "second-order cone" ) != std::string::npos ,
	  what + ": compute() refuses the cone" );
  bool solver_free = false;
  std::thread u( [ & ]() {
   if( ( solver_free = ibs->try_lock() ) )
    ibs->unlock();
   } );
  u.join();
  report( solver_free , what + ": after it the Solver is not locked" );
  b->unregister_Solver( ibs , true );
  };

 auto b = new AbstractBlock();
 fill( b );
 refused( b , "IntegralityBarrierSolver, a cone in the Block" );
 delete b;

 auto father = new AbstractBlock();
 auto sb = new AbstractBlock( father );
 fill( sb );
 father->add_nested_Block( sb );
 auto fobj = new FRealObjective( father , new LinearFunction() );
 fobj->set_sense( Objective::eMin , eNoMod );
 father->set_objective( fobj );
 refused( father , "IntegralityBarrierSolver, a cone in a sub-Block" );
 delete father;

 return( ok );
 }

/*--------------------------------------------------------------------------*/
/// the lock of the Block in the compute() of IntegralityBarrierSolver, on a
/// Block with a cone, which compute() refuses by an exception once it has
/// locked the Block: a write lock of another thread makes it wait, one of
/// another owner in this thread makes it return kBlockLocked, and the
/// exception gives the Block and the Solver back

bool check_ibs_lock( void )
{
 bool ok = true;
 auto report = [ & ]( bool cond , const std::string & what ) {
  std::cout << std::left << std::setw( 60 ) << what
            << ( cond ? "  OK" : "  KO" ) << std::endl;
  ok &= cond;
  };

 // x0 integer and x1 in [ -1 , 1 ], x0 >= | x1 | as a second-order cone,
 // min x0, as in check_ibs_refuses_cones()
 auto b = new AbstractBlock();
 auto x = new std::vector< ColVariable >( 2 );
 ( *x )[ 0 ].set_type( ColVariable::kInteger );
 b->add_static_variable( *x , "x" );
 auto box = new std::vector< BoxConstraint >( 2 );
 for( int i = 0 ; i < 2 ; ++i ) {
  ( *box )[ i ].set_variable( & ( *x )[ i ] );
  ( *box )[ i ].set_lhs( -1 );
  ( *box )[ i ].set_rhs( 1 );
  }
 b->add_static_constraint( *box , "box" );
 auto soc = new std::vector< SOConeConstraint >( 1 );
 ( *soc )[ 0 ].set_affine_map( { & ( *x )[ 0 ] , & ( *x )[ 1 ] } ,
			       { { 0 , 0 , 1 } , { 1 , 1 , 1 } } , 2 , {} ,
			       eNoMod );
 b->add_static_constraint( *soc , "soc" );
 LinearFunction::v_coeff_pair cost = { { & ( *x )[ 0 ] , 1 } };
 auto obj = new FRealObjective( b , new LinearFunction( std::move( cost ) ) );
 obj->set_sense( Objective::eMin , eNoMod );
 b->set_objective( obj );

 auto ibs = Solver::new_Solver( "IntegralityBarrierSolver" );
 b->register_Solver( ibs );
 ibs->set_par( ibs->str_par_str2idx( "strLMOBSCfg" ) ,
	       std::string( "LMOBSCfg.txt" ) );
 auto refuses = [ & ]( void ) {
  try {
   ibs->compute( false );
   }
  catch( std::invalid_argument & ) {
   return( true );
   }
  return( false );
  };

 int other = 0;  // the identity of another owner

 // a write lock of another thread: compute() waits until it is given back
 {
  std::latch held( 1 );
  std::latch release( 1 );
  std::atomic< bool > done = false;
  bool locked = false;
  bool thrown = false;
  std::thread holder( [ & ]() {
   locked = b->lock( & other );
   held.count_down();
   release.wait();
   if( locked )
    b->unlock( & other );
   } );
  held.wait();
  std::thread solver( [ & ]() {
   thrown = refuses();
   done = true;
   } );
  std::this_thread::sleep_for( std::chrono::milliseconds( 100 ) );
  const bool waited = ! done;
  release.count_down();
  holder.join();
  solver.join();
  report( locked && waited && thrown ,
	  "IntegralityBarrierSolver waits for the lock of a thread" );
  }

 // a write lock of another owner in this thread
 const bool locked = b->lock( & other );
 report( locked && ( ibs->compute( false ) == Solver::kBlockLocked ) ,
	 "IntegralityBarrierSolver, kBlockLocked under another owner" );
 if( locked )
  b->unlock( & other );

 // the exception gives the Block and the Solver back
 const bool thrown = refuses();
 const bool free = b->lock( & other );
 if( free )
  b->unlock( & other );
 bool solver_free = false;
 std::thread t( [ & ]() {
  solver_free = ibs->try_lock();
  if( solver_free )
   ibs->unlock();
  } );
 t.join();
 report( thrown && free && solver_free ,
	 "IntegralityBarrierSolver, an exception gives both back" );

 b->unregister_Solver( ibs , true );
 delete b;
 return( ok );
 }

}  // namespace

/*--------------------------------------------------------------------------*/
/*--------------------------------- MAIN -----------------------------------*/
/*--------------------------------------------------------------------------*/

int main( void )
{
 // the data: some optimal coordinates in the interior of their box and some
 // on either of its faces, which the ranges below give with a fixed seed
 std::mt19937 rg( 7 );
 std::uniform_real_distribution< double > ul( -4 , 0 ) , uu( 0 , 4 ) ,
  ua( 0.5 , 2 ) , ub( -6 , 6 ) , uc( -3 , 3 );
 for( int k = 0 ; k < K * N ; ++k )
  data.push_back( { ul( rg ) , uu( rg ) , ua( rg ) , ub( rg ) , uc( rg ) } );
 data[ fixed_coord ].u = data[ fixed_coord ].l;
 data[ unpriced_coord ].c = 0;

 const std::vector< Case > cases = {
  { "vanilla, gradient" ,               0 , 1 , 0 } ,
  { "vanilla, bundle direction" ,       0 , 1 , 1 } ,
  { "Away-step, gradient" ,             1 , 1 , 0 } ,
  { "Away-step, bundle direction" ,     1 , 1 , 1 } ,
  { "BPCG, gradient" ,                  2 , 1 , 0 } ,
  { "BPCG, bundle direction" ,          2 , 1 , 1 } ,
  { "vanilla, objective at x" ,         0 , 0 , 0 } ,
  // the test of the step of a bundle direction, with an eta of 0.5 and with
  // one close to 1, and under the gradient, where it changes nothing
  { "vanilla, bundle, eta 0.5" ,        0 , 1 , 1 , 0.5 } ,
  { "vanilla, bundle, eta 0.99" ,       0 , 1 , 1 , 0.99 } ,
  { "BPCG, bundle, eta 0.5" ,           2 , 1 , 1 , 0.5 } ,
  { "Away-step, bundle, eta 0.99" ,     1 , 1 , 1 , 0.99 } ,
  { "vanilla, gradient, eta 0.5" ,      0 , 1 , 0 , 0.5 } ,
  // the aggregate piece in place of the previous gradient, with the least
  // test, which refuses only the directions that do not decrease the
  // function (without it the method may stall, see eDirAggregate), and with
  // a larger one; the correction of a refused direction and the best bound,
  // each alone and together, also with an eta close to 1
  { "vanilla, aggregate, eta 1e-6" ,    0 , 1 , 3 , 1e-6 } ,
  { "vanilla, aggregate, eta 0.5" ,     0 , 1 , 3 , 0.5 } ,
  { "vanilla, bundle, corrected" ,      0 , 1 , 1 , 0.5 , 1 } ,
  { "vanilla, bundle, best bound" ,     0 , 1 , 1 , 0.5 , 0 , 1 } ,
  { "vanilla, aggregate, both" ,        0 , 1 , 3 , 0.99 , 1 , 1 } ,
  { "BPCG, bundle, corrected" ,         2 , 1 , 1 , 0.99 , 1 } ,
  { "Away-step, aggregate, both" ,      1 , 1 , 3 , 0.5 , 1 , 1 } ,
  // the primal-dual master with the least test, a refused step done again
  // with the gradient [see check_primal_dual() for the others]
  { "vanilla, primal-dual, eta 1e-6" ,  0 , 1 , 4 , 1e-6 } ,
  { "BPCG, objective at x" ,            2 , 0 , 0 } };

 bool all = true;
 for( const auto & c : cases ) {
  std::vector< LinearFunction * > costs;
  auto father = build( costs );
  auto fw = Solver::new_Solver( "FrankWolfeSolver" );
  father->register_Solver( fw );

  set_par( fw , "intLMOObj" , 2 );         // the sub-Block costs are in
  set_par( fw , "intAlgorithm" , c.algorithm );
  set_par( fw , "intCvxComb" , c.cvx_comb );
  set_par( fw , "intFWDirection" , c.direction );
  set_par( fw , "dblFWAccept" , c.accept );
  set_par( fw , "intFWOnReject" , c.on_reject );
  set_par( fw , "intFWBestLB" , c.best );
  set_par( fw , "intMaxIter" , 200000 );
  set_par( fw , "dblRelAcc" , 1e-10 );

  all &= check( fw , c.name );

  // the last case also changes the costs of the first sub-Block and asks
  // for the new optimum, i.e. the Modification has to reach the Solver
  if( &c == &cases.back() ) {
   for( int i = 0 ; i < N ; ++i ) {
    data[ i ].c = - data[ i ].c;
    costs[ 0 ]->modify_coefficient( i , data[ i ].c );
    }
   all &= check( fw , c.name + ", costs changed" );
   }

  // unregistered, the solver has to give the sub-Block back its Objective
  // as it was, i.e. without the ColVariable it added there
  father->unregister_Solver( fw );
  delete fw;
  const auto n_after = costs[ 1 ]->get_num_active_var();
  if( n_after != Block::Index( N - 1 ) ) {
   std::cout << c.name << ": the Objective of sub-Block 1 has " << n_after
             << " ColVariable after the solver left, not " << N - 1
             << "  KO" << std::endl;
   all = false;
   }
  for( auto sb : father->get_nested_Blocks() ) {
   auto s = sb->get_registered_solvers().front();
   sb->unregister_Solver( s );
   delete s;
   }
  delete father;
  }

 all &= check_other_solver();
 all &= check_lmo_modifications( 1 );
 all &= check_lmo_modifications( K );
 all &= check_refusals();
 all &= check_fixed_step();
 all &= check_primal_dual();
 all &= check_barrier_function();
 all &= check_ibs_refuses_cones();
 all &= check_ibs_lock();

 std::cout << ( all ? "All tests passed!!" : "Some test FAILED!!" )
           << std::endl;
 return( all ? 0 : 1 );
 }

/*--------------------------------------------------------------------------*/
/*------------------------- End File test.cpp ------------------------------*/
/*--------------------------------------------------------------------------*/
