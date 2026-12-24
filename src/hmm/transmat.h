#ifndef TRANSMAT_INCLUDED
#define TRANSMAT_INCLUDED

#include "seq/alignment.h"
#include "seq/local.h"
#include "seq/pfunc.h"
//#include "protpal/algebras.h"

// Start, End and Undef string constants
#define Grammar_start_state_name "Start"
#define Grammar_end_state_name   "End"
#define Grammar_undef_state_name "Undef"

// Grammar state enumeration. A trivial class purely for inheriting from
struct Grammar_state_enum
{
  enum { Start = -1, End = -2, UndefinedState = -3 };    // indices of special states
};

// transition matrix template
template <class T, class T_matrix = array2d<T> >
struct Transition_matrix : Grammar_state_enum, Stream_saver
{

  typedef typename T_matrix::Row_view    T_row;
  typedef typename T_matrix::Column_view T_column;

  T_matrix _matrix;

  T_row    start;   // start[STATE] == transition (Start, STATE)
  T_column end;     //   end[STATE] == transition (STATE, End)

  static inline int tm_index (int state) { return state + 2; }  // backward compatibility wrapper

  // transition accessors

  inline int tm_states() const { return _matrix.xsize() - 2; }

  inline T& transition (int source, int dest)
  {
#ifdef DART_DEBUG
    if (source == End || dest == Start)
      DART_DEBUG_ERROR ("HMMs can't have *->Start or End->* transitions");
#endif /* DART_DEBUG */
    return _matrix (tm_index(source), tm_index(dest));
  }

  inline const T& transition (int source, int dest) const
  {
#ifdef DART_DEBUG
    if (source == End || dest == Start)
      DART_DEBUG_ERROR ("HMMs can't have *->Start or End->* transitions");
#endif /* DART_DEBUG */
    return _matrix (tm_index(source), tm_index(dest));
  }

  T& start_to_end() { return _matrix (tm_index(Start), tm_index(End)); }
  const T& start_to_end() const { return _matrix (tm_index(Start), tm_index(End)); }

  // constructors

  Transition_matrix() :
    _matrix (tm_index(0), tm_index(0)),
    start (_matrix, tm_index(Start), tm_index(0), tm_index(0)),
    end (_matrix, tm_index(End), tm_index(0), tm_index(0))
  { }

  Transition_matrix (int states) :
    _matrix (tm_index(states), tm_index(states)),
    start (_matrix, tm_index(Start), tm_index(0), tm_index(states)),
    end (_matrix, tm_index(End), tm_index(0), tm_index(states))
  { }
  
  Transition_matrix (int states, T t) :
    _matrix (tm_index(states), tm_index(states), t),
    start (_matrix, tm_index(Start), tm_index(0), tm_index(states)),
    end (_matrix, tm_index(End), tm_index(0), tm_index(states))
  { }

  // copy constructor must make its own start & end views onto transition matrix...

  Transition_matrix (const Transition_matrix<T,T_matrix>& tm) :
    _matrix (tm._matrix),
    start (_matrix, tm_index(Start), tm_index(0), tm_index(tm.tm_states())),
    end (_matrix, tm_index(End), tm_index(0), tm_index(tm.tm_states()))
  { }

  // virtual destructor
  virtual ~Transition_matrix<T,T_matrix>() { }

  // assignment operator must rebuild start & end views
  Transition_matrix<T,T_matrix>& operator= (const Transition_matrix<T,T_matrix>& tm)
  {
    assign_transition_matrix (tm);
    return *this;
  }

  void assign_transition_matrix (const Transition_matrix<T,T_matrix>& tm)
  {
    _matrix = tm._matrix;
    start = T_row (_matrix, tm_index(Start), tm_index(0), tm_index(tm_states()));
    end = T_column (_matrix, tm_index(End), tm_index(0), tm_index(tm_states()));
  }

  // reset method
  void reset_transitions (const T& t) { template_for_contents (T_matrix, _matrix, tm) *tm = t; }

  // output method
  void show_transitions (ostream& o) const;

  // the show_transitions() method needs a bunch of virtuals
  // a templated base class might be cleaner, but i can't be arsed to code that right now...
  // (probably a better way to handle this would be with template specializations, c.f. Transducer_score_manipulator<> in "src/handel/transducer.h")
  virtual const char* element_descriptor() const { return "element"; }
  virtual int         element_width() const { return 1; }
  virtual void        show_element (const T& element, ostream& o) const { o << '?'; }
  void transmat_show_element (const T& element, ostream& o) const { show_element (element, o); }

};

typedef Transition_matrix<Score> Transition_scores;

//typedef Transition_matrix<bfloat> Transition_bfloats;

typedef Transition_matrix<PFunc> Transition_funcs;

template <class Transition_probs_base>
struct Concrete_transition_probs_template : Transition_probs_base
{

  // show methods
  const char* element_descriptor() const { return "probability"; }
  int         element_width() const { return 10; }
  void        show_element (const Prob& element, ostream& o) const
  {
    o.width(10);
    o << element;
  }
};

template <class Transition_scores_base>
struct Concrete_transition_scores_template : Transition_scores_base
{

  // show methods
  const char* element_descriptor() const { return "score"; }
  int         element_width() const { return 10; }
  void        show_element (const Score& element, ostream& o) const
  {
    o.width(10);
    o << element;
  }
};

// static helper methods for Transition_scores
struct Transition_methods : Grammar_state_enum
{
  static Score path_transition_score (const Transition_scores& ts, const vector<int>& state_path);

  // for each state, find all the states in (selection) that it has transitions into, keeping the order specified by (selection):
  template<class TScoreMatrix>
  static vector<vector<int> > selected_outgoing_states (const TScoreMatrix& ts, const vector<int>& selection);

  // for each state, find all the states in (selection) that have transitions into it, keeping the order specified by (selection):
  template<class TScoreMatrix>
  static vector<vector<int> > selected_incoming_states (const TScoreMatrix& ts, const vector<int>& selection);

  // do a topological sort of null states (sources first), throwing an exception if a cycle is detected
  template<class TScoreMatrix>
  static vector<int> topological_sort (const TScoreMatrix& ts, const vector<int>& null_states, bool suppress_cycle_warning = false);

  // eliminate null states
  // returns a matrix with the same dimensions, but transitions between "emit" (i.e. non-null) states
  // are increased to effectively incorporate sum over all paths via null states.
  //
  // if zero2null is true, then transition probs to null states are set to zero;
  //  otherwise, they are set to the sum-over-null-paths probability.
  //
  // if s is non-null, then the sum-over-null-paths probabilities from null to emit states are stored in the null->emit transitions of *s.
  //
  // See (Holmes, 2003) or comments in C++ file for algebra of state elimination and restoral.
  //  static Concrete_transition_probs eliminate (const Transition_bfloats& tp, const vector<int>& null_states, bool zero2null = true, Concrete_transition_probs* s = 0);
};

// template method code
#include "inline_transmat.h"

#endif
