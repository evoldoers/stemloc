#include "hmm/pairhmm.h"
#include "util/rnd.h"

// fraction by which forward & backward scores are allowed to differ, before a warning is issued
#define MAX_PERMISSIBLE_FORWARD_BACKWARD_DIFFERENCE_ERROR 0.01

Regexp Pair_HMM_scores::header_line_regexp ("^[ \t]*#");
Regexp Pair_HMM_scores::nonempty_line_regexp ("[^ \t]");

Pairwise_path Pair_HMM_scores::convert_state_path_to_alignment (const vector<int>& state_path) const
{
  Pairwise_path align;
  for_const_contents (vector<int>, state_path, s) align.append_column (dx(*s), dy(*s));
  return align;
}

int Pair_HMM_scores::path_transition_score (const vector<int>& state_path) const
{
  if (state_path.size() == 0) return start_to_end();
  int sc = start[state_path[0]];
  for (int i = 1; i < (int) state_path.size(); ++i) ScorePMulAcc (sc, transition (state_path[i-1], state_path[i]));
  ScorePMulAcc (sc, end[state_path.back()]);
  return sc;
}

int Pair_HMM_scores::path_emit_score (const vector<int>& state_path, const Score_profile& xseq, const Score_profile& yseq) const
{
  Pair_emit_score_calculator calculator (*this, xseq, yseq);
  int xpos = 0;
  int ypos = 0;
  int sc = 0;
  for_const_contents (vector<int>, state_path, s)
    {
      xpos += dx(*s);
      ypos += dy(*s);
      ScorePMulAcc (sc, calculator.calc_emit_score (*s, xpos, ypos));
    }
  return sc;
}

int Pair_HMM_scores::path_score (const vector<int>& state_path, const Score_profile& xseq, const Score_profile& yseq) const
{
  return ScorePMul (path_transition_score (state_path), path_emit_score (state_path, xseq, yseq));
}

vector<int> Pair_HMM_scores::null_states_unsorted() const
{
  vector<int> null;
  null.reserve (states());
  for (int s = 0; s < states(); ++s) if (state_type[s] == Null) null.push_back(s);
  return null;
}

vector<int> Pair_HMM_scores::emit_states() const
{
  vector<int> result;
  for (int s = 0; s < states(); ++s) if (state_type[s] != Null) result.push_back(s);
  return result;
}

vector<int> Pair_HMM_scores::null_states() const
{
  const vector<int> unsorted = null_states_unsorted();
  return Transition_methods::topological_sort (*this, unsorted);
}

Pair_HMM_counts::Pair_HMM_counts (const Pair_HMM_scores& hmm) : Pair_HMM<double> (hmm.states(), hmm.alphabet)
{
  for (int s = 0; s < states(); s++)
    {
      state_type[s] = (State_type) hmm.state_type[s];
      single_emit[s] = vector<double> (hmm.single_emit[s].size(), (double) 0);
      pair_emit[s] = array2d<double> (hmm.pair_emit[s].xsize(), hmm.pair_emit[s].ysize(), (double) 0);
      start[s] = end[s] = 0.;
      for (int d = 0; d < states(); ++d)
	transition(s,d) = 0.;
    }
  start_to_end() = 0;
  log_likelihood = 0;
}

Pair_emit_score_calculator::Pair_emit_score_calculator (const Pair_HMM_scores& hmm, const Score_profile& xseq, const Score_profile& yseq) :
  hmm(hmm), xseq(xseq), yseq(yseq), xseq_evolved (hmm.states(), (Score_profile*) 0)
{
  for (int s = 0; s < hmm.states(); ++s)
    if (hmm.state_type[s] == Pair_HMM_scores::EmitXY)
      {
	xseq_evolved[s] = new Score_profile;
	*xseq_evolved[s] = xseq.evolve (hmm.pair_emit[s]);
      }
}

Pair_emit_score_calculator::~Pair_emit_score_calculator()
{
  for_contents (vector<Score_profile*>, xseq_evolved, x) if (*x != 0) delete *x;
}

void Pair_DP_matrix_base::show (ostream& o) const
{
  save_flags (o);
  
  o << "                 0:*";
  for (int x = 1; x < xsize; x++)
    {
      o.width(9);
      right_align (o);
      o << x << ':' << score2char(xseq[x-1]);
    }
  o << "\n";
  for (int y = 0; y < ysize; y++)
    {
      for (int s = 0; s < states; s++)
	{
	  if (s == 0)
	    {
	      o.width(4);
	      right_align (o);
	      o << y << ':' << (y == 0 ? '*' : score2char(yseq[y-1])) << ' ';
	    }
	  else
	    o << "       ";
	  left_align (o);
	  o.width(2);
	  o << s;
	  for (int x = 0; x < xsize; x++)
	    {
	      o << " ";
	      right_align (o);
	      o.width(10);
	      ShowScore (cell[s](x,y), o);
	    }
	  o << "\n";
	}
    }
  o << "Final score: ";
  ShowScore (final_score, o);
  o << "\n";

  restore_flags (o);
}

void Pair_DP_matrix_base::show_sparse (ostream& o) const
{
  save_flags (o);
  
  o << "                 0:*";
  for (int x = 1; x < xsize; x++)
    {
      o.width(9);
      right_align (o);
      o << x << ':' << score2char(xseq[x-1]);
    }
  o << "\n";

  for (int y = 0; y < ysize; y++)
    for (int x = 0; x < xsize; x++)
      if (pair_env(x,y))
	{
	  o << "x=" << x;
	  if (x > 0)
	    o << '(' << score2char(xseq[x-1]) << ')';
	  o << ", y=" << y;
	  if (y > 0)
	    o << '(' << score2char(yseq[y-1]) << ')';
	  o << ':';
	  for (int s = 0; s < states; s++)
	    {
	      o << ' ' << hmm.state_name[s] << '(';
	      ShowScore (cell[s](x,y), o);
	      o << ')';
	    }
	  o << '\n';
	}
  o << "Final score (x=" << xsize-1 << ", y=" << ysize-1 << "): ";
  ShowScore (final_score, o);
  o << "\n";

  restore_flags (o);
}

void Pair_Viterbi_DP_matrix::fill()
{
  // check pair envelope is sane
  if (!pair_env(0,0) || !pair_env(xsize-1,ysize-1))
    {
      CLOGERR << "Warning -- pair envelope excludes start or end states\n";
      return;
    }

  // get null states
  const vector<int> null_states = hmm.null_states();
  const vector<int> emit_states = hmm.emit_states();

  // initialise top-left cell
  for_const_contents (vector<int>, emit_states, s)
    cell[*s](0,0) = -InfinityScore;
  for_const_contents (vector<int>, null_states, s)
    cell[*s] (0,0) = calc_score (*s, 0, 0, hmm.start[*s]);

  if (xsize == 1 && ysize == 1)
    {
      final_score = hmm.start_to_end();
      for_const_contents (vector<int>, null_states, s)
	final_score = max (final_score, ScorePMul (cell[*s](0,0), hmm.end[*s]));
    }
  else
    {
      // do top and left boundary conditions
      //
      for (int x = 1; x < xsize; x++)
	if (pair_env(x,0))
	  for (int s = 0; s < states; s++)
	    switch (hmm.state_type[s])
	      {
	      case Pair_HMM_scores::EmitX:
		cell[s] (x,0) = calc_score (s, x, 0, x==1 ? hmm.start[s] : -InfinityScore);
		break;
	      case Pair_HMM_scores::Null:
	      case Pair_HMM_scores::EmitY:
	      case Pair_HMM_scores::EmitXY:
		cell[s] (x,0) = -InfinityScore;
		break;
	      default:
		CLOG(6) << "Unknown state type!\n";
		cell[s] (x,0) = -InfinityScore;
		break;
	      }
      
      for (int y = 1; y < ysize; y++)
	if (pair_env(0,y))
	  for (int s = 0; s < states; s++)
	    switch (hmm.state_type[s])
	      {
	      case Pair_HMM_scores::EmitY:
		cell[s] (0,y) = calc_score (s, 0, y, y==1 ? hmm.start[s] : -InfinityScore);
		break;
	      case Pair_HMM_scores::Null:
	      case Pair_HMM_scores::EmitX:
	      case Pair_HMM_scores::EmitXY:
		cell[s] (0,y) = -InfinityScore;
		break;
	      default:
		CLOG(6) << "Unknown state type!\n";
		cell[s] (0,y) = -InfinityScore;
		break;
	      }
      
      // fill the matrix
      //
      for (int x = 1; x < xsize; x++)
	for (int y = 1; y < ysize; y++)
	  if (pair_env(x,y))
	    {
	      for_const_contents (vector<int>, emit_states, s)
		cell[*s] (x,y) = calc_score (*s, x, y, x==1 && y==1 && hmm.state_type[*s] == Pair_HMM_scores::EmitXY ? hmm.start[*s] : -InfinityScore);
	      for_const_contents (vector<int>, null_states, s)
		cell[*s] (x,y) = calc_score (*s, x, y, -InfinityScore);
	    }
      
      // get the final score
      //
      for (int s = 0; s < states; s++)
	final_score = max (final_score, ScorePMul (cell[s] (xsize-1, ysize-1), hmm.end[s]));
    }
  
  if (CTAGGING(-1,VITERBI_HMM)) { CL << "Viterbi HMM:\n"; hmm.show(CL); }
  if (CTAGGING(-1,DP_MATRIX VITERBI_MATRIX)) { CL << "Viterbi matrix:\n"; show(CL); }
  if (CTAGGING(-2,DP_MATRIX_SPARSE VITERBI_MATRIX_SPARSE)) { CL << "Viterbi matrix (sparse):\n"; show_sparse(CL); }
  CTAG(4,DP_SCORE VITERBI_SCORE) << "Viterbi log-likelihood is " << Score2Bits(final_score) << " bits\n";
}

Pair_forward_DP_matrix::Pair_forward_DP_matrix (const Pair_HMM_scores& hmm, const Score_profile& xseq, const Score_profile& yseq, const array2d<int>& pair_env)
  : Pair_DP_matrix_base (hmm, xseq, yseq, pair_env)
{
  fill();
}

void Pair_forward_DP_matrix::fill()
{
  // check pair envelope is sane
  if (!pair_env(0,0) || !pair_env(xsize-1,ysize-1))
    {
      CLOGERR << "Warning -- pair envelope excludes start or end states\n";
      return;
    }

  // get null states
  const vector<int> null_states = hmm.null_states();
  const vector<int> emit_states = hmm.emit_states();

  // initialise top-left cell
  for_const_contents (vector<int>, emit_states, s)
    cell[*s](0,0) = -InfinityScore;
  for_const_contents (vector<int>, null_states, s)
    cell[*s] (0,0) = calc_score (*s, 0, 0, hmm.start[*s]);
  
  if (xsize == 1 && ysize == 1)
    {
      final_score = hmm.start_to_end();
      for_const_contents (vector<int>, null_states, s)
	ScorePSumAcc (final_score, ScorePMul (cell[*s](0,0), hmm.end[*s]));
    }
  else
    {
      // do top and left boundary conditions
      //
      for (int x = 1; x < xsize; x++)
	if (pair_env(x,0))
	  for (int s = 0; s < states; s++)
	    switch (hmm.state_type[s])
	      {
	      case Pair_HMM_scores::Null:
	      case Pair_HMM_scores::EmitX:
		cell[s] (x,0) = calc_score (s, x, 0, x==1 ? hmm.start[s] : -InfinityScore);
		break;
	      case Pair_HMM_scores::EmitY:
	      case Pair_HMM_scores::EmitXY:
		cell[s] (x,0) = -InfinityScore;
		break;
	      default:
		CLOG(6) << "Unknown state type!\n";
		cell[s] (x,0) = -InfinityScore;
		break;
	      }

      for (int y = 1; y < ysize; y++)
	if (pair_env(0,y))
	  for (int s = 0; s < states; s++)
	    switch (hmm.state_type[s])
	      {
	      case Pair_HMM_scores::Null:
	      case Pair_HMM_scores::EmitY:
		cell[s] (0,y) = calc_score (s, 0, y, y==1 ? hmm.start[s] : -InfinityScore);
		break;
	      case Pair_HMM_scores::EmitX:
	      case Pair_HMM_scores::EmitXY:
		cell[s] (0,y) = -InfinityScore;
		break;
	      default:
		CLOG(6) << "Unknown state type!\n";
		cell[s] (0,y) = -InfinityScore;
		break;
	      }

      // fill the matrix
      //
      for (int x = 1; x < xsize; x++)
	for (int y = 1; y < ysize; y++)
	  if (pair_env(x,y))
	    {
	      for_const_contents (vector<int>, emit_states, s)
		cell[*s] (x,y) = calc_score (*s, x, y, x==1 && y==1 && hmm.state_type[*s] == Pair_HMM_scores::EmitXY ? hmm.start[*s] : -InfinityScore);
	      for_const_contents (vector<int>, null_states, s)
		cell[*s] (x,y) = calc_score (*s, x, y, -InfinityScore);
	    }

      // get the final score
      //
      for (int s = 0; s < states; s++)
	ScorePSumAcc (final_score, ScorePMul (cell[s] (xsize-1, ysize-1), hmm.end[s]));
    }

  if (CTAGGING(-1,FORWARD_HMM)) { CL << "Forward HMM:\n"; hmm.show(CL); }
  if (CTAGGING(-1,DP_MATRIX FORWARD_MATRIX)) { CL << "Forward matrix:\n"; show(CL); }
  if (CTAGGING(-2,DP_MATRIX_SPARSE FORWARD_MATRIX_SPARSE)) { CL << "Forward matrix (sparse):\n"; show_sparse(CL); }
  CTAG(4,DP_SCORE FORWARD_SCORE) << "Forward log-likelihood is " << Score2Bits(final_score) << " bits\n";
}

vector<int> Pair_forward_DP_matrix::sample_state_path() const
{
  vector<int> state_path;

  if (xsize > 1 || ysize > 1)
    {
      vector<int> sc (hmm.states());
      int x = xsize - 1;
      int y = ysize - 1;
      for (int s = 0; s < hmm.states(); s++)
	sc[s] = ScorePMul (cell[s](x,y), hmm.end[s]);
      int current_state = Rnd::choose (Score2ProbVecNorm (sc));
      
      while (1)
	{
	  state_path.push_back (current_state);
	  x -= hmm.dx (current_state);
	  y -= hmm.dy (current_state);
	  if (x == 0 && y == 0) break;
	  
	  for (int s = 0; s < hmm.states(); s++)
	    sc[s] = ScorePMul ((x < hmm.dx(s) || y < hmm.dy(s)) ? -InfinityScore : cell[s](x,y), hmm.transition(s,current_state));
	  vector<double> weight = Score2ProbVecNorm (sc);
	  int dx, dy;
	  bool reject_state;
	  do
	    {
	      current_state = Rnd::choose(weight);
	      dx = hmm.dx(current_state);
	      dy = hmm.dy(current_state);
	      reject_state = x < dx || y < dy ? TRUE : !pair_env(x-dx,y-dy);
	      if (reject_state)
		weight[current_state] = 0.;
	    }
	  while (reject_state);
	}
      
      reverse (state_path.begin(), state_path.end());
    }
  if (CTAGGING(3,TRACEBACK)) CL << "Sampled pair-HMM path posterior log-probability = " << Score2Bits (hmm.path_score (state_path, xseq, yseq) - final_score) << " bits\n";
  return state_path;
}

Pair_forward_backward_DP_matrix::Pair_forward_backward_DP_matrix (const Pair_HMM_scores& hmm, const Score_profile& xseq, const Score_profile& yseq, const array2d<int>& pair_env) :
  Pair_DP_matrix_base (hmm, xseq, yseq, pair_env),
  forward_matrix (hmm, xseq, yseq, pair_env),
  counts (hmm),
  forward_cell (forward_matrix.cell),
  forward_score (forward_matrix.final_score)
{
  fill();
}

void Pair_forward_backward_DP_matrix::fill()
{
  // check pair envelope is sane
  if (!pair_env(0,0) || !pair_env(xsize-1,ysize-1))
    {
      CLOGERR << "Warning -- pair envelope excludes start or end states\n";
      return;
    }

  // make const references for null_states & all types of emit_states
  vector<vector<int> > states_by_type (4);
  vector<int>& null_states (states_by_type[0]);
  null_states = hmm.null_states();
  reverse (null_states.begin(), null_states.end());  // we want the null states sorted in *reverse* topological order
  for (int t = 1; t < 4; ++t)
    for (int s = 0; s < hmm.states(); ++s)
      if (hmm.state_type[s] == t)
	states_by_type[t].push_back (s);
  
  // set log-likelihood
  counts.log_likelihood = Score2Nats(forward_score);

  if (xsize == 1 && ysize == 1)
    {
      counts.start_to_end() = Score2Prob (ScorePMul (hmm.start_to_end(), -forward_score));
      for_const_contents (vector<int>, null_states, s)
	{
	  const Score cell_sc = back_calc_score (*s, 0, 0);
	  cell[*s] (0,0) = cell_sc;
	  counts.start[*s] += Score2Prob (ScorePMul3 (cell_sc, hmm.start[*s], -forward_score));
	}
    }
  else
    {
      // fill the matrix
      //
      for (int x = xsize-1; x >= 0; x--)
	for (int y = ysize-1; y >= 0; y--)
	  if (pair_env(x,y))
	    for (int t = 0; t < 4; ++t)   // NB state type Null is filled first
	      {
		const int dx = hmm.type_dx ((Pair_HMM_scores::State_type) t);
		const int dy = hmm.type_dy ((Pair_HMM_scores::State_type) t);
		if (x >= dx && y >= dy)
		  if (pair_env(x-dx,y-dy))
		    for_const_contents (vector<int>, states_by_type[t], s)
		      cell[*s] (x,y) = back_calc_score (*s, x, y);
	      }
      
      // do start transitions
      //
      for (int s = 0; s < states; s++)
	{
	  const int x = hmm.dx(s);
	  const int y = hmm.dy(s);
	  if (x < xsize && y < ysize ? pair_env(x,y) : FALSE)
	    {
	      int state_start_sc = ScorePMul (cell[s] (x, y), hmm.start[s]);
	      counts.start[s] += Score2Prob (ScorePMul (state_start_sc, -forward_score));
	      ScorePSumAcc (final_score, state_start_sc);
	    }
	}

      // warn if over 1% difference in forward & backward scores
      if (abs (final_score - forward_score) > (int) abs (MAX_PERMISSIBLE_FORWARD_BACKWARD_DIFFERENCE_ERROR * (double) forward_score))
	CLOGERR << "Warning: forward score = " << forward_score << ", backward score = " << final_score << "\n";

      // dump matrices to log
      if (CTAGGING(-2,BACKWARD_HMM)) { CL << "Backward HMM:\n"; hmm.show(CL); }
      if (CTAGGING(-1,DP_MATRIX BACKWARD_MATRIX)) { CL << "Backward matrix:\n"; show(CL); }
      if (CTAGGING(-2,DP_MATRIX_SPARSE BACKWARD_MATRIX_SPARSE)) { CL << "Backward matrix (sparse):\n"; show_sparse(CL); }
      CTAG(3,DP_SCORE BACKWARD_SCORE) << "Backward log-likelihood is " << Score2Bits(final_score) << " bits\n";
    }

  if (CTAGGING(4,DP_COUNTS)) { CL << "Pair-HMM counts from forward-backward matrix:\n"; counts.show(CL); }
}
