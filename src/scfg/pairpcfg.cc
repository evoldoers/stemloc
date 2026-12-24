#include "scfg/pairpcfg.h"
#include "util/vector_output.h"

Pair_PCFG::Pair_PCFG (int states) :
  Pair_CFG<PFunc> (states, PFunc(0.0)),
  group_suffix (0)
{ }

Pair_PCFG::Pair_PCFG (int states, const vector<vector<sstring> >& group_suffix) :
  Pair_CFG<PFunc> (states, PFunc(0.0)),
  group_suffix (&group_suffix)
{ }

Pair_PCFG::Pair_PCFG (const Pair_PHMM& hmm)
  : Pair_CFG<PFunc> (hmm)
{
  // doesn't set group_suffix, because that's fucking private in Pair_PHMM. ho hum
}

Pair_PCFG::Pair_PCFG (const Pair_CFG_scores& cfg)
  : Pair_CFG<PFunc> (cfg, PFunc())
{
  // transition matrix
  for (int src = Start; src < cfg.states(); ++src)
    if (src != End)
      for (int dest = End; dest < cfg.states(); ++dest)
	if (dest != Start)
	  if (cfg.transition(src,dest) > -InfinityScore)
	    transition(src,dest) = PFunc (Score2Prob (cfg.transition(src,dest)));
  // emissions
  for (int s = 0; s < cfg.states(); ++s)
    for (int e = 0; e < (int) cfg.emit[s].size(); ++e)
      if (cfg.emit[s][e] > -InfinityScore)
	emit[s][e] = PFunc (Score2Prob (cfg.emit[s][e]));
}

Pair_CFG_scores Pair_PCFG::eval_cfg_scores (const PScores& var_scores) const
{
  if (CTAGGING(3,CFG_PFUNC))
    {
      CL << "Evaluating CFG scores from PFunc's:\n";
      show(CL);
    }
  if (CTAGGING(1,CFG_PSCORES))
    {
      CL << "Using the following PScores to evaluate CFG scores:\n";
      var_scores.show(CL);
    }
  Pair_CFG_scores cfg_scores (*this);
  cfg_scores.name = name;
  cfg_scores.state_name = state_name;
  for (int src = 0; src < states(); src++)
    {
      for (int dest = 0; dest < states(); dest++)
	cfg_scores.transition(src,dest) = transition(src,dest).eval_sc(var_scores);
      for (int i = 0; i < (int) emit[src].size(); ++i)
	cfg_scores.emit[src][i] = emit[src][i].eval_sc(var_scores);
      cfg_scores.start[src] = start[src].eval_sc(var_scores);
      cfg_scores.end[src] = end[src].eval_sc(var_scores);
    }
  cfg_scores.start_to_end() = start_to_end().eval_sc(var_scores);
  if (CTAGGING(-1,CFG_SCORES))
    {
      CL << "Evaluated the following CFG scores from PFunc's:\n";
      cfg_scores.show (CL);
    }
  return cfg_scores;
}

void Pair_PCFG::inc_var_counts (PCounts& var_counts,
				const PScores& var_scores,
				const Pair_CFG_counts& cfg_counts,
				const Prob model_count) const
{
  assert_same_dimensions (cfg_counts);
  for (int src = 0; src < states(); src++)
    {
      for (int dest = 0; dest < states(); dest++)
	transition(src,dest).inc_var_counts (var_counts, var_scores, cfg_counts.transition(src,dest) * model_count);
      for (int i = 0; i < (int) emit[src].size(); ++i)
	emit[src][i].inc_var_counts (var_counts, var_scores, cfg_counts.emit[src][i] * model_count);
      start[src].inc_var_counts (var_counts, var_scores, cfg_counts.start[src] * model_count);
      end[src].inc_var_counts (var_counts, var_scores, cfg_counts.end[src] * model_count);
    }
  start_to_end().inc_var_counts (var_counts, var_scores, cfg_counts.start_to_end() * model_count);
}

void Pair_PCFG::factor_in_null_model (const Alphabet_group& null_emit)
{
  const int A = alphabet().size();
  for (int s = 0; s < states(); ++s)
    {
      const State_type t = state_type[s];
      if (!is_emit_type(t)) continue;
      const int A_xl = t & EmitXL ? A : 1;
      const int A_xr = t & EmitXR ? A : 1;
      const int A_yl = t & EmitYL ? A : 1;
      const int A_yr = t & EmitYR ? A : 1;
      for (int xl = 0; xl < A_xl; ++xl)
	for (int xr = 0; xr < A_xr; ++xr)
	  for (int yl = 0; yl < A_yl; ++yl)
	    for (int yr = 0; yr < A_yr; ++yr)
	      {
		const int idx = emit_xl_mul(t) * xl + emit_xr_mul(t) * xr + emit_yl_mul(t) * yl + emit_yr_mul(t) * yr;
		PFunc& e = emit[s][idx];
		if (!e.is_zero())
		  {
		    if (t & EmitXL) e /= null_emit[xl];
		    if (t & EmitXR) e /= null_emit[xr];
		    if (t & EmitYL) e /= null_emit[yl];
		    if (t & EmitYR) e /= null_emit[yr];
		  }
	      }
    }
}

void Pair_PCFG::factor_in_null_extend (const Boolean_group& null_extend)
{
  for (int d = 0; d < states(); ++d)
    {
      // factor null_extend.n out of Start transition, not End transition...
      // ...because Start transition only gets used once, but End may get used many times
      if (!transition(Start,d).is_zero())
	transition(Start,d) /= null_extend.n;
      // the rest involves null_extend.y, & so is only relevant for emit states
      const State_type t = state_type[d];
      if (!is_emit_type(t)) continue;
      PFunc f = 1;
      if (t & EmitXL) f *= null_extend.y;
      if (t & EmitXR) f *= null_extend.y;
      if (t & EmitYL) f *= null_extend.y;
      if (t & EmitYR) f *= null_extend.y;
      for (int s = Start; s < states(); ++s)
	if (s != End)
	  if (!transition(s,d).is_zero())
	    transition(s,d) /= f;
    }
  if (!transition(Start,End).is_zero())
    transition(Start,End) /= null_extend.n;
}

Odds_PCFG::Odds_PCFG() : Pair_PCFG (0)
{ }

Odds_PCFG::Odds_PCFG (int states, Alphabet_group null_emit, Boolean_group null_extend) :
  Pair_PCFG (states),
  null_emit (null_emit),
  null_extend (null_extend)
{ }

Odds_PCFG::Odds_PCFG (int states, PScope& pscope) :
  Pair_PCFG (states),
  null_emit (pscope.new_alphabet_group (CFG_alphabet, 1, "nullEmit")),
  null_extend (pscope.new_boolean_group ("nullExtend"))
{ }
