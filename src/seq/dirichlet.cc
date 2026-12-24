#include "seq/dirichlet.h"
#include "util/math_fn.h"
#include "util/vector_output.h"

Dirichlet_mixture::Dirichlet_mixture (const vector<Prob>& pseudocounts)
  : log_cpt_prior (1, (Loge) 0),
    alpha (1, vector<vector<Prob> > (1, pseudocounts))
{ }

Dirichlet_mixture::Dirichlet_mixture (int group_size, int components)
  : log_cpt_prior (components, -Prob2Nats (components)),
    alpha (components, vector<vector<Prob> > (1, vector<Prob> (group_size, (Prob) 0)))
{ }

Dirichlet_mixture::Dirichlet_mixture (const vector<int>& group_size, int components)
  : log_cpt_prior (components, -Prob2Nats (components)),
    alpha (components, vector<vector<Prob> > (group_size.size()))
{
  for (int cpt = 0; cpt < components; ++cpt)
    for (int g = 0; g < (int) group_size.size(); ++g)
      alpha[cpt][g] = vector<Prob> (group_size[g], (Prob) 0);
}

Dirichlet_mixture::Dirichlet_mixture (const Multigroup& multigroup, int components)
  : log_cpt_prior (components, -Prob2Nats (components)),
    alpha (components, vector<vector<Prob> > (multigroup.size()))
{
  for (int cpt = 0; cpt < components; ++cpt)
    for (int g = 0; g < (int) multigroup.size(); ++g)
      alpha[cpt][g] = vector<Prob> (multigroup[g].group_size, (Prob) 0);
}

void Dirichlet_mixture::assert_consistent() const
{
  for (int cpt = 0; cpt < components(); ++cpt)
    {
      if ((int) alpha[cpt].size() != groups())
	THROW Standard_exception ("Dirichlet mixture structure internally inconsistent");
      for (int g = 0; g < groups(); ++g)
	if ((int) alpha[cpt][g].size() != vars(g))
	  THROW Standard_exception ("Dirichlet mixture structure internally inconsistent");
    }
}

void Dirichlet_mixture::calc_log_evidence (const PCounts& pcounts,
					   const vector<PGroup>& pgroups,
					   vector<Loge>& log_evidence,
					   Loge& log_total_evidence) const
{
  log_evidence = vector<Loge> (components());
  log_total_evidence = -InfinityScore;

  vector<vector<Prob> > counts_plus_pseudocounts = alpha[0];  // use alpha[0] just to get dimensions right
  for (int cpt = 0; cpt < components(); ++cpt)
    {
      log_evidence[cpt] = log_cpt_prior[cpt];
      for (int group_idx = 0; group_idx < groups(); ++group_idx)
	{
	  for (int var_idx = 0; var_idx < vars(group_idx); ++var_idx)
	    counts_plus_pseudocounts[group_idx][var_idx] = abs (pcounts[pgroups[group_idx]][var_idx]) + alpha[cpt][group_idx][var_idx];
	  NatsPMulAcc (log_evidence[cpt],
		       Math_fn::log_dirichlet_normaliser (counts_plus_pseudocounts[group_idx])
		       - Math_fn::log_dirichlet_normaliser (alpha[cpt][group_idx]));
	}
      NatsPSumAcc (log_total_evidence, log_evidence[cpt]);
    }
  if (CTAGGING(2,DIRICHLET)) CL << "Dirichlet log-evidence = (" << log_evidence << "), total " << log_total_evidence << "\n"; 
}

void Dirichlet_mixture::postcalc_optimise_scores (const PCounts& pcounts,
						  const vector<PGroup>& pgroups,
						  const vector<Loge>& log_evidence,
						  const Loge& log_total_evidence,
						  PScores& pscores) const
{
  vector<Prob> posterior (components());
  for (int cpt = 0; cpt < components(); ++cpt)
    posterior[cpt] = Nats2Prob (log_evidence[cpt] - log_total_evidence);
  
  for (int group_idx = 0; group_idx < groups(); ++group_idx)
    {
      vector<Prob> avg_val (vars(group_idx), (Prob) 0);
      vector<Prob> cpt_val (vars(group_idx));
      for (int cpt = 0; cpt < components(); ++cpt)
	{
	  double norm = 0;
	  for (int var_idx = 0; var_idx < vars(group_idx); ++var_idx)
	    {
	      cpt_val[var_idx] = abs (pcounts[pgroups[group_idx]][var_idx]) + alpha[cpt][group_idx][var_idx];
	      norm += cpt_val[var_idx];
	    }
	  //	  CLOG(6) << "cpt_val#" << cpt << ": (" << cpt_val << ")\n";
	  for (int var_idx = 0; var_idx < vars(group_idx); ++var_idx)
	    avg_val[var_idx] += posterior[cpt] * cpt_val[var_idx] / norm;
	}
      //      CLOG(6) << "avg_val" << ": (" << avg_val << ")\n";
      for (int var_idx = 0; var_idx < vars(group_idx); ++var_idx)
	pscores[pgroups[group_idx]][var_idx] = Prob2Score (avg_val[var_idx]);
    }
}

void Dirichlet_mixture::initialise_default_scores (PScores& pscores, const vector<PGroup>& pgroups) const
{
  for (int g = 0; g < groups(); ++g)
    {
      vector<Prob> avg_val (vars(g), (Prob) 0);
      for (int cpt = 0; cpt < components(); ++cpt)
	{
	  const double norm = accumulate (alpha[cpt][g].begin(), alpha[cpt][g].end(), 0.0);
	  if (norm > 0)
	    for (int var_idx = 0; var_idx < vars(g); ++var_idx)
	      avg_val[var_idx] += Nats2Prob (log_cpt_prior[cpt]) * alpha[cpt][g][var_idx] / norm;
	}
      for (int var_idx = 0; var_idx < vars(g); ++var_idx)
	pscores.group[pgroups[g].group_idx][var_idx] = Prob2Score (avg_val[var_idx]);
    }
}

Laplace_prior::Laplace_prior (const PGroup& pgroup, double k, double krange)
  : Dirichlet_mixture (pgroup.group_size, 1)
{
  for (int v = 0; v < pgroup.group_size; ++v)
    alpha[0][0][v] = k * Math_fn::math_pow (krange, v / max (pgroup.group_size - 1, 1));
}

Dirichlet_assignment::Dirichlet_assignment (const Dirichlet_mixture& mixture, const vector<PGroup>& pgroups) : mixture(mixture), pgroups(pgroups)
{
  mixture.assert_consistent();
  if (mixture.groups() != (int) pgroups.size())
    THROW Standard_exception ("Wrong number of groups for Dirichlet mixture assignment");
  for (int g = 0; g < mixture.groups(); ++g)
    if (pgroups[g].group_size != mixture.vars(g))
      THROW Standard_exception ("Group size mismatch in Dirichlet mixture assignment");
}

void Dirichlet_assignment::calc_log_evidence (const PCounts& pcounts)
{
  mixture.calc_log_evidence (pcounts, pgroups, log_evidence, log_total_evidence);
}

void Dirichlet_assignment::optimise_scores (const PCounts& pcounts, PScores& pscores)
{
  if (CTAGGING(2,PCOUNTS))
    pcounts.show (CL);
  calc_log_evidence (pcounts);
  mixture.postcalc_optimise_scores (pcounts, pgroups, log_evidence, log_total_evidence, pscores);
}

void Dirichlet_assignment::initialise_default_scores (PScores& pscores) const
{
  mixture.initialise_default_scores (pscores, pgroups);
}

void Dirichlet_prior::clear()
{
  assignment.clear();
}

void Dirichlet_prior::assign (const vector<PGroup>& pgroups, const Dirichlet_mixture& mixture)
{
  assignment [Multigroup (pgroups)] = Dirichlet_assignment (mixture, pgroups);
}

void Dirichlet_prior::assign (const PGroup& pgroup, const Dirichlet_mixture& mixture)
{
  vector<PGroup> pgroups (1, pgroup);
  assign (pgroups, mixture);
}

void Dirichlet_prior::assign_Laplace (const PGroup& pgroup, const double laplace_pseudocount, const double pseudocount_range_ratio)
{
  assign (pgroup, Laplace_prior (pgroup, laplace_pseudocount, pseudocount_range_ratio));
}

void Dirichlet_prior::assign_Laplace (PScores& pscores_ref, const double laplace_pseudocount, const double pseudocount_range_ratio)
{
  assignment.clear();
  for (int g = 0; g < pscores_ref.groups(); ++g)
    {
      PGroup pg (g, pscores_ref.group_size (g));
      assign_Laplace (pg, laplace_pseudocount, pseudocount_range_ratio);
    }
}

void Dirichlet_prior::assign_Laplace (PScores& pscores_ref, set<int>& mutable_pgroups, const double laplace_pseudocount, const double pseudocount_range_ratio)
{
  assignment.clear();
  for_const_contents (set<int>, mutable_pgroups, g)
    {
      PGroup pg (*g, pscores_ref.group_size (*g));
      assign_Laplace (pg, laplace_pseudocount, pseudocount_range_ratio);
    }
}

void Dirichlet_prior::optimise (const PCounts& pcounts)
{
  for_contents (Assignment_set, assignment, ass) (*ass).second.optimise_scores (pcounts, *pscores);
}

void Dirichlet_prior::initialise() const
{
  for_const_contents (Assignment_set, assignment, ass) (*ass).second.initialise_default_scores (*pscores);
}
