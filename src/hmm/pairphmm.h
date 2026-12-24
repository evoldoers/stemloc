#ifndef PAIR_PHMM_INCLUDED
#define PAIR_PHMM_INCLUDED

#include "hmm/pairhmm.h"
#include "seq/pfunc.h"

class Pair_PHMM : public Pair_HMM<PFunc>
{
private:
  const PScope* pscope;  // for Telegraph calibration
  const vector<vector<sstring> >* group_suffix;   // for display only

public:
  Pair_PHMM (Pair_HMM<PFunc>& hmm);
  Pair_PHMM (int states, const Alphabet& alphabet);
  Pair_PHMM (int states, const Alphabet& alphabet, const vector<vector<sstring> >& group_suffix);

  Pair_HMM_scores eval_hmm_scores (const PScores& var_scores) const;

  void inc_var_counts (PCounts&               var_counts,
		       const PScores&         var_scores,
		       const Pair_HMM_counts& hmm_counts,
		       const Prob             model_count = 1.0) const;

  const char* element_descriptor() const { return "probability functions"; }
  int  element_width() const { return 16; }
  void show_element (const PFunc& element, ostream& o) const { element.show(o,group_suffix); }
};

#endif /* PAIR_PHMM_INCLUDED */
