#ifndef SINGLETMPL_INCLUDED
#define SINGLETMPL_INCLUDED

#include "seq/alignment.h"
#include "seq/local.h"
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

  Single_state_typing() : _alphabet(0), state_type() { }
  Single_state_typing (int states, const Alphabet& alph) : _alphabet (&alph), state_type (states, (State_type) Emit) { }
  Single_state_typing (const Single_state_typing& base) : _alphabet (base._alphabet), state_type (base.state_type) { }

  // assignment operator

  Single_state_typing& operator= (const Single_state_typing& base)
  {
    _alphabet = base._alphabet;
    state_type = base.state_type;
    return *this;
  }

  // accessors
  const Alphabet& alphabet() const { if (_alphabet==0) THROWEXPR("Alphabet undefined"); return *_alphabet; }
  inline int states() const { return state_type.size(); }   // excludes start & end states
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

  // constructors

  Single_HMM() :
    Single_state_typing(),
    Transition_matrix<T>(),
    name (Single_HMM_default_name),
    state_name(),
    emit()
  { }

  Single_HMM (int states, const Alphabet& alphabet) :
    Single_state_typing (states, alphabet),
    Transition_matrix<T> (states),
    name (Single_HMM_default_name),
    state_name (states, sstring (Single_HMM_default_state_prefix)),
    emit (states, vector<T> (alphabet.size()))
  {
    for (int s = 0; s < states; ++s)
      state_name[s] << (s + 1);
  }
  
  Single_HMM (int states, const Alphabet& alphabet, T t) :
    Single_state_typing (states, alphabet),
    Transition_matrix<T> (states, t),
    name (Single_HMM_default_name),
    state_name (states, sstring (Single_HMM_default_state_prefix)),
    emit (states, vector<T> (alphabet.size(), t))
  {
    for (int s = 0; s < states; ++s)
      state_name[s] << (s + 1);
  }

  // copy constructors

  Single_HMM (const Single_HMM<T>& hmm) :
    Single_state_typing (hmm),
    Transition_matrix<T> (hmm),
    name (hmm.name),
    state_name (hmm.state_name),
    emit (hmm.emit)
  { }

  template<class S>
  Single_HMM (const Single_HMM<S>& hmm) :
    Single_state_typing (hmm.states(), hmm.alphabet()),
    Transition_matrix<T> (hmm.states()),
    name (hmm.name),
    state_name (hmm.state_name),
    emit (hmm.states(), vector<T> (hmm.alphabet().size()))
  {
    state_type = hmm.state_type;
  }

  template<class S>
  Single_HMM (const Single_HMM<S>& hmm, T t) :
    Single_state_typing (hmm.states(), hmm.alphabet()),
    Transition_matrix<T> (hmm.states(), t),
    name (hmm.name),
    state_name (hmm.state_name),
    emit (hmm.states(), vector<T> (hmm.alphabet().size(), t))
  {
    state_type = hmm.state_type;
  }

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

  // reset method

  void reset (const T& t)
  {
    Transition_matrix<T>::reset_transitions (t);
    emit = vector<vector<T> > (states(), vector<T> (alphabet().size(), t));
  }

  // debugging output method
  void show (ostream& o) const;

protected:

  // dimensional comparison

  template<class S>
  bool same_dimensions (const Single_HMM<S>& s) const
    {
      if (state_type != s.state_type) return 0;
      for (int i = 0; i < states(); ++i)
	if (emit[i].size() != s.emit[i].size()) return 0;
      return 1;
    }
};

template<class T>
struct Single_meta_HMM : Single_HMM<T>
{
  // the metascore vector is a hack that allows certain states to be flagged as incurring site- and sequence-specific scores.
  // the original reason for this is to allow masking, but it also allows for Genewise-style splice site prediction,
  // among other things.
  vector<vector<int> > metascore_idx;   // metascore_idx[state] = index of metascore vector used by state <state>

  // helpers

  // constructors

  Single_meta_HMM() :
    Single_HMM<T>()
  { }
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
  // constructor
  Single_HMM_scores();

  // templated copy constructor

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
  void show_element (const bool& element, ostream& o) const { o << element; }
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

// template method code

template <class T>
void Single_HMM<T>::show (ostream& o) const
{
  int old_prec = o.precision(3);
  this->save_flags (o);
  this->right_align (o);

  const int w = this->element_width();

  this->show_transitions (o);

  o << "Emission profile " << this->element_descriptor() << ":\n";
  if (_alphabet)
    {
      o << "         ";
      for (int s = 0; s < _alphabet->size(); s++)
	{
	  sstring text;
	  text << (char) toupper (_alphabet->int2char(s)) << '=' << s;
	  o.width(w+1);
	  o << text;
	}
      o << "\n";
    }
  for (int i = 0; i < this->tm_states(); i++)
    {
      o << "State ";
      this->left_align (o);
      o.width(2);
      o << i << " (";
      this->right_align (o);
      for (int x = 0; x < (int) emit[i].size(); x++)
	{ o.width(w); Single_HMM<T>::show_element(emit[i][x],o); if (x < (int) emit[i].size()-1) o << " "; }
      o << ")";
      if (state_type[i] == Null) o << "  [null]";
      o << "\n";
    }
  this->restore_flags (o);
  o.precision (old_prec);
}

#endif
