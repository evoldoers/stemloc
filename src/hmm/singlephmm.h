#ifndef SINGLE_PHMM_INCLUDED
#define SINGLE_PHMM_INCLUDED

#include "hmm/singletmpl.h"
#include "hmm/singlefastdp.h"
#include "seq/pfunc.h"
#include "seq/gff.h"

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

// Single_local_PHMM is an adapter class that makes local likelihood-ratio models out of global absolute-likelihood models
class Single_local_PHMM : public Single_PHMM
{
public:
  // the global model
  const Single_PHMM& global;

  // null model PGroups
  Alphabet_group null_emit;
  Boolean_group  null_extend;

  // Metascore index of mask (-1 if no mask)
  const int mask_metascore_idx;

  // flag to factor in null model
  const bool factor_in_null_model;

  // database search method
  void search (const PScores& pscores,
	       const Sequence_database& db,
	       GFF_list& results,
	       const vector<int>& reverse_states,
	       Single_matrix_factory& matrix_factory = Single_fast_matrix_factory::instance,
	       const char* source = "local",
	       const char* feature = "match",
	       const char* pattern = "") const;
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
