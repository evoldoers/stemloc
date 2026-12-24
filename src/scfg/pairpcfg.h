#ifndef PAIR_PCFG_INCLUDED
#define PAIR_PCFG_INCLUDED

#include "scfg/paircfgdp.h"
#include "hmm/singlephmm.h"
#include "hmm/pairphmm.h"
#include "seq/dirichlet.h"

class Pair_PCFG : public Pair_CFG<PFunc>
{
private:
  const vector<vector<sstring> >* group_suffix;   // for display only

public:
  Pair_PCFG (int states);
  Pair_PCFG (int states, const vector<vector<sstring> >& group_suffix);
  Pair_PCFG (const Pair_PHMM& hmm);
  Pair_PCFG (const Pair_CFG_scores& cfg);

  Pair_CFG_scores eval_cfg_scores (const PScores& var_scores) const;

  void inc_var_counts (PCounts&               var_counts,
		       const PScores&         var_scores,
		       const Pair_CFG_counts& cfg_counts,
		       const Prob             model_count = 1.0) const;

  const char* element_descriptor() const { return "probability functions"; }
  int  element_width() const { return 16; }
  void show_element (const PFunc& element, ostream& o) const { element.show(o,group_suffix); }

  // method to factor in null model
  void factor_in_null_model (const Alphabet_group& null_emit);
  void factor_in_null_extend (const Boolean_group& null_extend);
};

struct Odds_PCFG : Pair_PCFG
{
  // null model
  Alphabet_group null_emit;
  Boolean_group null_extend;
  // constructors
  Odds_PCFG (int states, Alphabet_group null_emit, Boolean_group null_extend);
  Odds_PCFG (int states, PScope& pscope);
  Odds_PCFG();
};

#endif /* PAIR_PCFG_INCLUDED */
