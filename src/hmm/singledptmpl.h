#ifndef SINGLE_DP_TMPL_INCLUDED
#define SINGLE_DP_TMPL_INCLUDED

#include <time.h>
#include "hmm/singletmpl.h"

// abstract DP interfaces

// matrix factory interface

struct Single_matrix_factory
{
  virtual ~Single_matrix_factory() { }
};

// templates for Viterbi, Forward, Forward-Backward
//
// the template class EmitScoreCalculator must provide the following methods...
//
//     EmitScoreCalculator (const Single_HMM_scores& hmm, const Named_profile& seq);   // constructor
//     Score calc_emit_score (int state, int seqpos) const;
//     Score accum_emit_score (int posterior_sc, Single_HMM_counts& counts, vector<Metaprob>& metacounts, int state, int seqpos);
//     Score path_score (const vector<int>& state_path) const;   // only used by sample_state_path()
//     static const char* calc_type();  // identifies this EmitScoreCalculator
//
// ...and the following data members...
//
//     Named_profile& seq;            // the sequence
//     const Single_HMM_scores& hmm;  // the HMM topology & scores
//     char char_at_pos (int x);      // display method

// base class for all matrices
template <class EmitScoreCalculator>
class Single_DP_matrix_base : public EmitScoreCalculator, protected Stream_saver
{
public:
  array2d<Score>   cell;        // the matrix itself

  const int        size;        // equals seq.size() + 1
  const int        states;      // excludes start & end states
  int              final_score;
  
  // base constructor
  Single_DP_matrix_base (const Single_HMM_scores& hmm, const Named_profile& seq) :
    EmitScoreCalculator (hmm, seq),
    cell (hmm.states(), seq.size() + 1),
    size (seq.size() + 1),
    states (hmm.states()),
    final_score (-InfinityScore)
    {
      this->alphabet = &hmm.alphabet();
      if (CTAGGING(4,ALLOC)) CL << "Allocated DP matrix:  " << size << "  cells by  " << states << "  states\n";
      if (CTAGGING(-3,DP_HMM)) { CL << "HMM passed to DP matrix:\n"; hmm.show(CL); }
    }

  // display methods
  void show (ostream& o) const;

protected:
  // method to calculate cell + transition score
  inline Score calc_transition_score (int src_st, int dest_st, int src_column) const
  { return ScorePMul (cell (src_st, src_column), this->hmm.transition (src_st, dest_st)); }
  // timing stuff
  void report_speed (clock_t start_time, const char* matrix_type);
};

// methods code

// method to display a matrix
template <class EmitScoreCalculator>
void Single_DP_matrix_base <EmitScoreCalculator>::show (ostream& o) const
{
  save_flags (o);
  
  o << "    ";
  o << "        0:*";
  for (int x = 0; x < size - 1; x++)
    {
      o.width(9);
      right_align (o);
      o << x + 1 << ':' << this->char_at_pos(x);
    }
  o << "\n";
  for (int s = 0; s < states; s++)
    {
      left_align (o);
      o.width(4);
      o << s;
      for (int x = 0; x < size; x++)
	{
	  o << " ";
	  right_align (o);
	  o.width(10);
	  ShowScore (cell(s,x), o);
	}
      o << "\n";
    }
  o << "Final score: ";
  ShowScore (final_score, o);
  o << "\n";

  restore_flags (o);
}

// timing method
template <class EmitScoreCalculator>
void Single_DP_matrix_base <EmitScoreCalculator>::report_speed (clock_t start_time, const char* matrix_type)
{
  if (CTAGGING (2, CELLS_PER_SEC))
    {
      clock_t end_time = clock();
      const int n_cells = cell.xsize() * cell.ysize();
      const double n_secs = ((double) (end_time - start_time)) / (double) CLOCKS_PER_SEC;
      const double cells_per_sec = ((double) n_cells) / n_secs;
      CL << matrix_type << " " << this->calc_type() << " fill: " << n_cells << " cells in " << n_secs << " seconds (" << cells_per_sec << " cells/sec)\n";
    }
}

#endif
