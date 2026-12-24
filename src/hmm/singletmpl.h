#ifndef SINGLETMPL_INCLUDED
#define SINGLETMPL_INCLUDED

#include "hmm/transmat.h"

// import Grammar_state_enum
typedef Grammar_state_enum HMM_state_enum;

// default names
#define Single_HMM_default_name         "Singlet_HMM"
#define Single_HMM_default_state_prefix "Singlet_HMM_state_"

// State type enumeration for single HMMs.
// Each state in a single HMM can have one of two types: emit or null.
// This base class carries a list of state types,
// plus an optional alphabet (mandatory for Telegraph i/o)
class Single_state_typing
{
protected:
  const Alphabet* _alphabet;

public:
  enum State_type { Null = 0, Emit = 1 };
  vector<State_type> state_type;

  // constructors

  Single_state_typing (const Single_state_typing& base) : _alphabet (base._alphabet), state_type (base.state_type) { }

  // assignment operator

  Single_state_typing& operator= (const Single_state_typing& base)
  {
    _alphabet = base._alphabet;
    state_type = base.state_type;
    return *this;
  }
};

// A template class for a transition matrix, a single-HMM state typing and a set of emit profiles
// Applications of this template include arrays of HMM scores, Baum-Welch counts and PFunc's (symbolic differentiable functions)
template<class T>
class Single_HMM : public Single_state_typing, public Transition_matrix<T>
{
public:
  sstring name;
  vector<sstring> state_name;

  vector<vector<T> > emit;

  // copy constructors

  Single_HMM (const Single_HMM<T>& hmm) :
    Single_state_typing (hmm),
    Transition_matrix<T> (hmm),
    name (hmm.name),
    state_name (hmm.state_name),
    emit (hmm.emit)
  { }

  // assignment operator

  Single_HMM<T>& operator= (const Single_HMM<T>& hmm)
  {
    ((Single_state_typing&) *this) = hmm;
    ((Transition_matrix<T>&) *this) = hmm;
    name = hmm.name;
    state_name = hmm.state_name;
    emit = hmm.emit;
    return *this;
  }

protected:

};

template<class T>
struct Single_meta_HMM : Single_HMM<T>
{
  // the metascore vector is a hack that allows certain states to be flagged as incurring site- and sequence-specific scores.
  // the original reason for this is to allow masking, but it also allows for Genewise-style splice site prediction,
  // among other things.
  vector<vector<int> > metascore_idx;   // metascore_idx[state] = index of metascore vector used by state <state>

};

// Single_HMM_scores contains transition and emission scores
// It is used as a template by other Single_HMM classes for dimensions, topology etc
//
// NB for backward-compatibility reasons, paths through Single_HMM's are all assumed to be global
// & *implicitly* have "ghost" Start states at the beginning and End states at the end.
//
// This may change, but for now, the wrapper calls to Transition_methods have to call
// make_global_path() and make_local_path() to add & remove these states appropriately.
//
struct Single_HMM_scores : Single_meta_HMM<Score>
{

  // assignment
  Single_HMM_scores& operator= (const Single_HMM_scores& s);

  const char* element_descriptor() const { return "scores"; }
  int  element_width() const { return 10; }
  void show_element (const Score& element, ostream& o) const { ShowScore (element, o); }
};

// Single_HMM_derivatives contains derivatives (w.r.t. some variable) of transition probabilities
//
struct Single_HMM_derivatives : Single_HMM<double>
{
  sstring wrt;  // derivative is "with respect to" (wrt) the parameter described in this string
  const char* element_descriptor() const { return wrt.c_str(); }
  int  element_width() const { return 10; }
  void show_element (const double& element, ostream& o) const { o << element; }
};

// Single_HMM_mask structure is used to restrict Single_HMM_scores parameter updates (e.g. during simple expectation maximization).
// The classes in "em.h" provide a more flexible way of achieving this.
//
struct Single_HMM_mask : Single_HMM<int>
{

  const char* element_descriptor() const { return "update flags"; }
  int  element_width() const { return 10; }
};

// Single_HMM_counts structure contains expected transition- and emission-usage counts
//
// NB:    Expected usage count for transition T   =   T * dP/dT    where P is the likelihood
//
struct Single_HMM_counts : Single_HMM<Prob>
{
  Loge   log_likelihood;    //  log(P)

  const char* element_descriptor() const { return "counts"; }
  int  element_width() const { return 10; }
  void show_element (const Prob& element, ostream& o) const { o << element; }
};

#endif
