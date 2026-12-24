#ifndef SINGLE_PHMM_INCLUDED
#define SINGLE_PHMM_INCLUDED

#include "hmm/singletmpl.h"
#include "seq/pfunc.h"

class Single_PHMM : public Single_meta_HMM<PFunc>
{
private:
  const PScope* pscope;  // for Telegraph calibration
  const vector<vector<sstring> >* group_suffix;   // for display only

public:

  const char* element_descriptor() const { return "probability functions"; }
  int  element_width() const { return 16; }
  void show_element (const PFunc& element, ostream& o) const { element.show(o,group_suffix); }
};

typedef Transition_matrix<PFunc> Transition_funcs;

class Transition_funcs_concrete : public Transition_funcs
{
public:
  // inherited virtuals
  const char* element_descriptor() const { return "probability functions"; }
  int  element_width() const { return 16; }
  void show_element (const PFunc& element, ostream& o) const { element.show(o); }
};

#endif
