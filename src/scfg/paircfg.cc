#include <stack>
#include "scfg/paircfg.h"
#include "seq/stockholm.h"
#include "util/vector_output.h"

#define _CFGIDX_N 0
#define _CFGIDX_0 1
#define _CFGIDX_1 CFG_alphabet_size
#define _CFGIDX_2 (CFG_alphabet_size * CFG_alphabet_size)
#define _CFGIDX_3 (CFG_alphabet_size * CFG_alphabet_size * CFG_alphabet_size)
#define _CFGIDX_4 (CFG_alphabet_size * CFG_alphabet_size * CFG_alphabet_size * CFG_alphabet_size)

int Pair_CFG_state_typing::_emit_sz[EmitStateTypes] =
{ _CFGIDX_N, _CFGIDX_1, _CFGIDX_1, _CFGIDX_2,
  _CFGIDX_1, _CFGIDX_2, _CFGIDX_2, _CFGIDX_3,
  _CFGIDX_1, _CFGIDX_2, _CFGIDX_2, _CFGIDX_3,
  _CFGIDX_2, _CFGIDX_3, _CFGIDX_3, _CFGIDX_4 };

int Pair_CFG_state_typing::_emit_xl_mul[EmitStateTypes] =
{ _CFGIDX_N, _CFGIDX_0, _CFGIDX_N, _CFGIDX_0,
  _CFGIDX_N, _CFGIDX_0, _CFGIDX_N, _CFGIDX_0,
  _CFGIDX_N, _CFGIDX_0, _CFGIDX_N, _CFGIDX_0,
  _CFGIDX_N, _CFGIDX_0, _CFGIDX_N, _CFGIDX_0 };

int Pair_CFG_state_typing::_emit_xr_mul[EmitStateTypes] =
{ _CFGIDX_N, _CFGIDX_N, _CFGIDX_0, _CFGIDX_1,
  _CFGIDX_N, _CFGIDX_N, _CFGIDX_0, _CFGIDX_1,
  _CFGIDX_N, _CFGIDX_N, _CFGIDX_0, _CFGIDX_1,
  _CFGIDX_N, _CFGIDX_N, _CFGIDX_0, _CFGIDX_1 };

int Pair_CFG_state_typing::_emit_yl_mul[EmitStateTypes] =
{ _CFGIDX_N, _CFGIDX_N, _CFGIDX_N, _CFGIDX_N,
  _CFGIDX_0, _CFGIDX_1, _CFGIDX_1, _CFGIDX_2,
  _CFGIDX_N, _CFGIDX_N, _CFGIDX_N, _CFGIDX_N,
  _CFGIDX_0, _CFGIDX_1, _CFGIDX_1, _CFGIDX_2 };

int Pair_CFG_state_typing::_emit_yr_mul[EmitStateTypes] =
{ _CFGIDX_N, _CFGIDX_N, _CFGIDX_N, _CFGIDX_N,
  _CFGIDX_N, _CFGIDX_N, _CFGIDX_N, _CFGIDX_N,
  _CFGIDX_0, _CFGIDX_1, _CFGIDX_1, _CFGIDX_2,
  _CFGIDX_1, _CFGIDX_2, _CFGIDX_2, _CFGIDX_3 };

const char* Pair_CFG_state_type_enum::state_type_string (State_type t)
{
  switch (t)
    {
    case Null: return "Null"; break;
    case EmitXL: return "EmitXL"; break;
    case EmitXR: return "EmitXR"; break;
    case EmitXLR: return "EmitXLR"; break;
    case EmitYL: return "EmitYL"; break;
    case EmitYR: return "EmitYR"; break;
    case EmitYLR: return "EmitYLR"; break;
    case EmitXLYL: return "EmitXLYL"; break;
    case EmitXLYR: return "EmitXLYR"; break;
    case EmitXLYLR: return "EmitXLYLR"; break;
    case EmitXRYL: return "EmitXRYL"; break;
    case EmitXRYR: return "EmitXRYR"; break;
    case EmitXRYLR: return "EmitXRYLR"; break;
    case EmitXLRYL: return "EmitXLRYL"; break;
    case EmitXLRYR: return "EmitXLRYR"; break;
    case EmitXLRYLR: return "EmitXLRYLR"; break;
    case Bifurc: return "Bifurc"; break;
    case BifurcRevY: return "BifurcRevY"; break;
    case Undefined: return "Undefined"; break;
    default: return "[unknown]"; break;
    }
  return "UnreachableText";
}

void Pair_CFG_state_typing::init_bifurc (int state, int l, int r)
{
  state_type[state] = Bifurc;
  bifurc[state] = Bifurcation (l, r);
}

Pair_CFG_branch::Pair_CFG_branch (int xl, int xr, int yl, int yr, int p)
  : xl(xl), xr(xr), yl(yl), yr(yr), parent(p), lchild(-1), rchild(-1), revy(0)
{ }

int Pair_CFG_parse_tree::new_branch (int xl, int xr, int yl, int yr, int p)
{
  push_back (Pair_CFG_branch (xl, xr, yl, yr, p));
  return size() - 1;
}

int Pair_CFG_parse_tree::new_lchild (int xl, int xr, int yl, int yr, int p)
{
  const int lc = new_branch (xl, xr, yl, yr, p);
  (*this)[p].lchild = lc;
  return lc;
}

int Pair_CFG_parse_tree::new_rchild (int xl, int xr, int yl, int yr, int p)
{
  const int rc = new_branch (xl, xr, yl, yr, p);
  (*this)[p].rchild = rc;
  return rc;
}

void Pair_CFG_parse_tree::show (ostream& out, const vector<State_type>* state_type) const
{
  typedef pair<int,int> Branch_indent;
  stack<Branch_indent> next_branch;
  next_branch.push (Branch_indent (0, 0));
  while (!next_branch.empty())
    {
      const Branch_indent bi = next_branch.top();
      const Pair_CFG_branch& b = (*this) [bi.first];
      const int indent = bi.second;
      next_branch.pop();
      for (int i = 0; i < indent; ++i)
	out << ' ';
      out << "[" << b.xl << ".." << b.xr << "," << b.yl << ".." << b.yr << "]";
      for_const_contents (vector<int>, b.path, s)
	{
	  out << " " << *s;
	  if (*s == Grammar_state_enum::Start)
	    out << "(Start)";
	  else if (*s == Grammar_state_enum::End)
	    out << "(End)";
	  else if (state_type)
	    out << "(" << state_type_string ((*state_type)[*s]) << ")";
	}
      out << "\n";
      if (b.has_children())
	{
	  next_branch.push (Branch_indent (b.rchild, indent+1));
	  next_branch.push (Branch_indent (b.lchild, indent+1));
	}
    }
}

void Pair_CFG_local_path::show (ostream& out) const
{
  out << "xstart=" << xstart << " xlen=" << xlen << " ystart=" << ystart << " ylen=" << ylen << " path=(" << path << ")\n";
}

Pair_CFG_local_path::Pair_CFG_local_path (int xstart, int xlen, int ystart, int ylen, const vector<int>& path)
  : xstart (xstart), xlen (xlen), ystart (ystart), ylen (ylen), path (path)
{ }

Pair_CFG_local_path::Pair_CFG_local_path()
{ }

Pair_CFG_state_typing& Pair_CFG_state_typing::operator= (const Pair_CFG_state_typing& base)
{
  assign_state_typing (base);
  return *this;
}

void Pair_CFG_state_typing::assign_state_typing (const Pair_CFG_state_typing& base)
{
  state_type = base.state_type;
  bifurc = base.bifurc;
}

void Pair_CFG_state_typing::indent_xr (Pair_CFG_parse_tree& parse_tree, int node, int offset)
{
  if (node < 0) return;
  parse_tree[node].xr += offset;
  indent_xr (parse_tree, parse_tree[node].lchild, offset);
  indent_xr (parse_tree, parse_tree[node].rchild, offset);
}

void Pair_CFG_state_typing::indent_yr (Pair_CFG_parse_tree& parse_tree, int node, int offset)
{
  if (node < 0) return;
  parse_tree[node].yr += offset;
  indent_yr (parse_tree, parse_tree[node].lchild, offset);
  indent_yr (parse_tree, parse_tree[node].rchild, offset);
}

void Pair_CFG_state_typing::indent_yl (Pair_CFG_parse_tree& parse_tree, int node, int offset)
{
  if (node < 0) return;
  parse_tree[node].yl += offset;
  indent_yl (parse_tree, parse_tree[node].lchild, offset);
  indent_yl (parse_tree, parse_tree[node].rchild, offset);
}

Pair_CFG_parse_tree Pair_CFG_state_typing::parse (const Pair_CFG_local_path& local_path) const
{
  // get parse tree
  const Pair_CFG_parse_tree parse_tree = parse (local_path.path, local_path.xstart, local_path.ystart);
  // check co-ords
  const Pair_CFG_branch& b = parse_tree.front();
  if (b.xl != local_path.xstart || b.xr != local_path.xstart + local_path.xlen
      || b.yl != local_path.ystart || b.yr != local_path.ystart + local_path.ylen) {
    CLOGERR << "State types:\n";
    for (int i = 0; i < states(); ++i)
      CL << " " << i << ": " << state_type_string (state_type[i]) << "\n";
    CLOGERR << "Parse tree:\n";
    parse_tree.show (CL);
    CLOGERR << "Local path:\n";
    local_path.show (CL);
    THROWEXPR ("Parse tree coords (xl=" << b.xl << ", xr=" << b.xr << ", yl=" << b.yl << ", yr=" << b.yr << ") don't match local path coords (xstart=" << local_path.xstart << ", xlen=" << local_path.xlen << ", ystart=" << local_path.ystart << ", ylen=" << local_path.ylen << ")");
  }
  // return
  return parse_tree;
}

Pair_CFG_parse_tree Pair_CFG_state_typing::parse (const vector<int>& state_path, int xstart, int ystart) const
{
  // during parsing, xr & yr vars in Pair_CFG_branch are measured as negative offsets from length
  // xl,xr,yl,yr keep track of the no. of residues emitted to left & right in X & Y for current branch only
  int xl = 0;
  int xr = 0;
  int yl = 0;
  int yr = 0;
  vector<int> xlen (1, (int) 0);  // for each branch: X-residues emitted by branch & all its children
  vector<int> ylen (1, (int) 0);  // for each branch: Y-residues emitted by branch & all its children
  Pair_CFG_parse_tree parse_tree (0, 0);
  // main parser loop
  for (int i = 0; i < (int) state_path.size(); ++i)
    {
      const int s = state_path[i];
      Pair_CFG_branch& current = parse_tree.back();
      current.path.push_back (s);
      if (i == 0)
	{
	  if (s != HMM_state_enum::Start) THROWEXPR ("No Start state");
	  continue;
	}
      if (s == HMM_state_enum::Start) THROWEXPR ("Unexpected Start state");
      if (s == HMM_state_enum::End)
	{
	  // find last parent with no right child
	  int c = parse_tree.size() - 1;  // child index
	  int p = -1;
	  while (c != 0)
	    {
	      p = parse_tree[c].parent;
	      xlen[p] += xlen[c];
	      ylen[p] += ylen[c];
	      if (parse_tree[p].rchild < 0) break;
	      // we just completed a right child, so update xr/yr for left-child (or xr/yl if type=BifurcRevY)
	      const int lc = parse_tree[p].lchild;
	      indent_xr (parse_tree, lc, xlen[c]);
	      if (parse_tree[p].revy)
		indent_yl (parse_tree, lc, ylen[c]);  // BifurcRevY
	      else
		indent_yr (parse_tree, lc, ylen[c]);  // Bifurc
	      c = p;
	    }
	  if (c > 0)
	    {
	      if (i == (int) state_path.size() - 1) THROWEXPR ("Nonempty stack");
	      // create right child
	      const Pair_CFG_branch& left = parse_tree[c];
	      if (parse_tree[p].revy)
		parse_tree.new_rchild (left.xl + xlen[c], left.xr, left.yl, left.yr + ylen[c], p);  // BifurcRevY
	      else
		parse_tree.new_rchild (left.xl + xlen[c], left.xr, left.yl + ylen[c], left.yr, p);  // Bifurc
	      xlen.push_back (0);
	      ylen.push_back (0);
	    }
	  else
	    if (i < (int) state_path.size() - 1) THROWEXPR ("Empty stack");

	  xl = xr = yl = yr = 0;
	}
      else  // s != End
	{
	  if (i == (int) state_path.size() - 1) THROWEXPR ("Unterminated branch");
	  const State_type t = state_type[s];
	  if (is_bifurc_type (t))
	    {
	      const int p = parse_tree.size() - 1;
	      parse_tree.new_lchild (current.xl + xl, current.xr + xr, current.yl + yl, current.yr + yr, p);
	      parse_tree[p].revy = t == BifurcRevY;
	      xlen.push_back (0);
	      ylen.push_back (0);
	      xl = xr = yl = yr = 0;
	    }
	  else  // emit state
	    {
	      if (t & EmitXL) { ++xl; ++xlen.back(); }
	      if (t & EmitXR) { ++xr; ++xlen.back(); }
	      if (t & EmitYL) { ++yl; ++ylen.back(); }
	      if (t & EmitYR) { ++yr; ++ylen.back(); }
	    }
	}
    }
  // calculate true xr & yr coords by adding subtracting from length
  // also add (xstart,ystart) to (xl,xr,yl,yr) so local alignments have correct co-ords
  const int total_xlen = xlen[0];
  const int total_ylen = ylen[0];

  if (CTAGGING(-1,PAIR_CFG_PARSE_TREE))
    CL << "In Pair_CFG_state_typing::parse: xstart=" << xstart << " ystart=" << ystart << " xlen=(" << xlen << ") ylen=(" << ylen << ")\n";
  for_contents (Pair_CFG_parse_tree, parse_tree, b)
    {
      if (CTAGGING(-1,PAIR_CFG_PARSE_TREE))
	CL << "Offsetting Pair_CFG_branch coords: xl=" << b->xl << " xr=" << b->xr << " yl=" << b->yl << " yr=" << b->yr << "\n";
      b->xl += xstart;
      b->yl += ystart;
      b->xr = xstart + total_xlen - b->xr;
      b->yr = ystart + total_ylen - b->yr;
    }
  return parse_tree;
}

vector<vector<Pair_CFG_state_type_enum::Bifurcation_left_parent> > Pair_CFG_state_typing::left_parent() const
{
  vector<vector<Bifurcation_left_parent> > lp (states());
  for (int s = 0; s < states(); ++s)
    if (is_bifurc_type (state_type[s]))
      lp[bifurc[s].r].push_back (Bifurcation_left_parent (bifurc[s].l, s));
  return lp;
}

vector<vector<Pair_CFG_state_type_enum::Bifurcation_right_parent> > Pair_CFG_state_typing::right_parent() const
{
  vector<vector<Bifurcation_right_parent> > rp (states());
  for (int s = 0; s < states(); ++s)
    if (is_bifurc_type (state_type[s]))
      rp[bifurc[s].l].push_back (Bifurcation_right_parent (bifurc[s].r, s));
  return rp;
}

bool Pair_CFG_state_typing::test_state_types_valid() const
{
  if (state_type.size() != bifurc.size()) return 0;
  for (int s = 0; s < states(); ++s)
    {
      const State_type& t = state_type[s];
      if (!test_state_type_defined(t))
	return 0;
      const Bifurcation& b = bifurc[s];
      if (is_bifurc_type(t))
	{
	  if (b.l < 0 || b.l >= states() || b.r < 0 || b.r >= states()) return 0;
	  if (is_emit_type (state_type[b.l]) || is_emit_type (state_type[b.r])) return 0;
	}
      else
	if (!b.null()) return 0;
    }
  return 1;
}

bool Pair_CFG_state_typing::is_single_CFG() const
{
  for (int state = 0; state < states(); ++state)
    {
      const int type = state_type[state];
      if (emit_dyl(type) || emit_dyr(type)) return FALSE;
    }
  return TRUE;
}

void Pair_CFG_scores::init_emit (int state, State_type type, Score sc)
{
  Pair_CFG<Score>::init_emit (state, type, sc);
}

vector<int> Pair_CFG_scores::emit_states() const
{
  vector<int> result;
  for (int s = 0; s < states(); ++s) if (is_emit_type (state_type[s])) result.push_back(s);
  return result;
}

vector<int> Pair_CFG_scores::nonemit_states_unsorted() const
{
  vector<int> result;
  for (int s = 0; s < states(); ++s) if (!is_emit_type (state_type[s])) result.push_back(s);
  return result;
}

vector<int> Pair_CFG_scores::nonemit_states() const
{
  // the following #if'd-out line ensures bifurcation states are properly sorted (i.e. filled after their target states)
  //  if bifurcations involving empty subsequences are allowed.
  // however, this requires that bifurcation states never bifurcate back to themselves
  //  (since bifurcations are considered to be null transitions).
  // practically, it's more useful to have self-looping bifurcations than empty-subsequence bifurcations,
  //  so this code is not compiled in, but it's left here in case, one day, I decide to make this optional.
  //
  // Addendum (29/1/2004): ran into problems with the TKF structure tree grammar, which *does* have self-looping empty bifurcations.
  // Fixed this by patching the grammar to add direct transitions that reproduce the effect of these bifurcations.
#if FALSE
  ((Pair_CFG_scores*) this) -> add_fake_bifurcation_transitions();  // a hacky cast for a hacky technique
#endif /* FALSE */
  const vector<int> unsorted = nonemit_states_unsorted();
  return Transition_methods::topological_sort (*this, unsorted);
}

void Pair_CFG_scores::zero_outgoing_bifurcation_transitions()
{
  for (int s = 0; s < states(); ++s)
    if (is_bifurc_type (state_type[s]))
      for (int d = 0; d < states(); ++d)
	transition (s, d) = -InfinityScore;
}

vector<vector<int> > Pair_CFG_scores::selected_outgoing_states (const vector<int>& selection) const
{
  ((Pair_CFG_scores*) this) -> zero_outgoing_bifurcation_transitions();  // cast away const.. hacky
  return Transition_methods::selected_outgoing_states (*this, selection);
}

vector<vector<int> > Pair_CFG_scores::selected_incoming_states (const vector<int>& selection) const
{
  ((Pair_CFG_scores*) this) -> zero_outgoing_bifurcation_transitions();  // cast away const.. hacky
  return Transition_methods::selected_incoming_states (*this, selection);
}

Score Pair_CFG_scores::path_transition_score (const Pair_CFG_parse_tree& parse_tree) const
{
  Score sc = 0;
  for_const_contents (Pair_CFG_parse_tree, parse_tree, b)
    ScorePMulAcc (sc, Transition_methods::path_transition_score (*this, b->path));
  return sc;
}

Score Pair_CFG_scores::path_emit_score (const Pair_CFG_parse_tree& parse_tree, const Digitized_biosequence& dsqx, const Digitized_biosequence& dsqy) const
{
  Score sc = 0;
  for_const_contents (Pair_CFG_parse_tree, parse_tree, b)
    {
      int xl = b->xl;
      int xr = b->xr;
      int yl = b->yl;
      int yr = b->yr;
      for_const_contents (vector<int>, b->path, s)
	if (*s >= 0)
	  {
	    const State_type t = state_type[*s];
	    if (is_emit_type(t))
	      {
		int emit_idx = 0;
		if (t & EmitXL) emit_idx += emit_xl_mul(t) * dsqx[xl++];
		if (t & EmitXR) emit_idx += emit_xr_mul(t) * dsqx[--xr];
		if (t & EmitYL) emit_idx += emit_yl_mul(t) * dsqy[yl++];
		if (t & EmitYR) emit_idx += emit_yr_mul(t) * dsqy[--yr];
		const Score emit_sc = emit[*s][emit_idx];
		ScorePMulAcc (sc, emit_sc);
	      }
	  }
    }
  return sc;
}

Score Pair_CFG_scores::path_score (const Pair_CFG_parse_tree& parse_tree, const Digitized_biosequence& dsqx, const Digitized_biosequence& dsqy) const
{
  return ScorePMul (path_transition_score (parse_tree), path_emit_score (parse_tree, dsqx, dsqy));
}

void Pair_CFG_scores::show_score_breakdown (const Pair_CFG_parse_tree& parse_tree, const Digitized_biosequence& dsqx, const Digitized_biosequence& dsqy, ostream& out) const
{
  typedef pair<int,int> Branch_indent;
  stack<Branch_indent> next_branch;
  next_branch.push (Branch_indent (0, 0));
  while (!next_branch.empty())
    {
      const Branch_indent bi = next_branch.top();
      const Pair_CFG_branch& b = parse_tree[bi.first];
      const int indent = bi.second;
      next_branch.pop();
      int xl = b.xl;
      int xr = b.xr;
      int yl = b.yl;
      int yr = b.yr;
      for (int i = 0; i < indent; ++i)
	out << ' ';
      out << "[" << b.xl << ".." << b.xr << "," << b.yl << ".." << b.yr << "]";
      for (int pos = 0; pos < (int) b.path.size(); ++pos)
	{
	  const int d = b.path[pos];
	  if (pos > 0)
	    {
	      const int s = b.path[pos-1];
	      const Score trans_sc = transition (s, d);
	      out << ' ';
	      if (trans_sc >= 0) out << '+';
	      ShowScore(trans_sc,out);
	      out << '(' << s << "=>" << d << ')';
	    }
	  if (d >= 0)
	    {
	      const State_type t = state_type[d];
	      if (is_emit_type(t))
		{
		  int emit_idx = 0;
		  vector<int> emitted (4, -1);
		  if (t & EmitXL) emit_idx += emit_xl_mul(t) * (emitted[0] = dsqx[xl++]);
		  if (t & EmitXR) emit_idx += emit_xr_mul(t) * (emitted[1] = dsqx[--xr]);
		  if (t & EmitYL) emit_idx += emit_yl_mul(t) * (emitted[2] = dsqy[yl++]);
		  if (t & EmitYR) emit_idx += emit_yr_mul(t) * (emitted[3] = dsqy[--yr]);
		  sstring emit_string ("....");
		  for (int i = 0; i < 4; ++i)
		    if (emitted[i] >= 0)
		      emit_string[i] = alphabet().int2char_uc (emitted[i]);
		  const Score emit_sc = emit[d][emit_idx];
		  out << ' ';
		  if (emit_sc >= 0) out << '+';
		  ShowScore(emit_sc,out);
		  out << '(' << emit_string << ')';
		}
	    }
	}
      out << "\n";
      if (b.has_children())
	{
	  next_branch.push (Branch_indent (b.rchild, indent+1));
	  next_branch.push (Branch_indent (b.lchild, indent+1));
	}
    }
}

set<int> Pair_CFG_branch::get_paired_states (const vector<State_type>& state_type)
{
  set<int> paired_states;
  for (int s = 0; s < (int) state_type.size(); ++s)
    {
      const int t = state_type[s];
      if ((t & EmitXL && t & EmitXR) || (t & EmitYL && t & EmitYR))
	paired_states.insert (s);
    }
  return paired_states;
}

Pair_CFG_alignment Pair_CFG_branch::alignment (const vector<Pair_CFG_branch>& parse_tree, const vector<State_type>& state_type, const set<int>& paired_states, const Named_profile& npx, const Named_profile& npy) const
{
  sstring xlfold, ylfold, xrfold, yrfold;
  vector<State_type> parse;
  int xlpos = xl;
  int xrpos = xr;
  int ylpos = yl;
  int yrpos = yr;
  for (int i = 0; i < (int) path.size(); ++i)
    {
      const int s = path[i];
      if (s < 0) continue;
      const State_type t = state_type[s];
      const int emitl = t & (EmitXL | EmitYL);
      const int emitr = t & (EmitXR | EmitYR);
      int xlc = 0, xrc = 0, ylc = 0, yrc = 0;
      if (t & EmitXL) xlc = npx.dsq[xlpos++];
      if (t & EmitXR) xrc = npx.dsq[--xrpos];
      if (t & EmitYL) ylc = npy.dsq[ylpos++];
      if (t & EmitYR) yrc = npy.dsq[--yrpos];
      const bool is_paired_state = paired_states.find(s) != paired_states.end();
      const bool is_xpaired = is_paired_state && (t & EmitXL) && (t & EmitXR);
      const bool is_ypaired = is_paired_state && (t & EmitYL) && (t & EmitYR);
      const int wcx = is_xpaired && xlc == CFG_alphabet.complement (xrc);
      const int wcy = is_ypaired && ylc == CFG_alphabet.complement (yrc);
      if (emitl)
	{
	  xlfold << (t & EmitXL ? (is_xpaired ? (wcx ? (char) FOLD_LCHAR : (char) NONWC_LCHAR) : (char) NOFOLD_CHAR) : (char) GAP_CHAR);
	  ylfold << (t & EmitYL ? (is_ypaired ? (wcy ? (char) FOLD_LCHAR : (char) NONWC_LCHAR) : (char) NOFOLD_CHAR) : (char) GAP_CHAR);
	}
      if (emitr)
	{
	  xrfold << (t & EmitXR ? (is_xpaired ? (wcx ? (char) FOLD_RCHAR : (char) NONWC_RCHAR) : (char) NOFOLD_CHAR) : (char) GAP_CHAR);
	  yrfold << (t & EmitYR ? (is_ypaired ? (wcy ? (char) FOLD_RCHAR : (char) NONWC_RCHAR) : (char) NOFOLD_CHAR) : (char) GAP_CHAR);
	}
      if (t != Null)
	parse.push_back (t);
    }
  if (has_children())
    {
      const Pair_CFG_alignment lchild_align = parse_tree[lchild].alignment (parse_tree, state_type, paired_states, npx, npy);
      const Pair_CFG_alignment rchild_align = parse_tree[rchild].alignment (parse_tree, state_type, paired_states, npx, npy);
      xlfold << lchild_align.xfold << rchild_align.xfold;
      ylfold << lchild_align.yfold << rchild_align.yfold;
      parse.insert (parse.end(), lchild_align.parse.begin(), lchild_align.parse.end());
      parse.insert (parse.end(), rchild_align.parse.begin(), rchild_align.parse.end());
      if (revy) THROWEXPR ("BifurcRevY state unimplemented for alignment views");
    }
  else
    parse.push_back (Null);  // Null in parse indicates a leaf node
  reverse (xrfold.begin(), xrfold.end());
  reverse (yrfold.begin(), yrfold.end());
  xlfold << xrfold;
  ylfold << yrfold;
  Pair_CFG_alignment align (npx, npy);
  align.parse.swap (parse);
  ((char_string::basic_string&)align.xfold).swap (xlfold);
  ((char_string::basic_string&)align.yfold).swap (ylfold);
  align.xstart = xl;
  align.ystart = yl;
  return align;
}

Pair_CFG_alignment Pair_CFG_parse_tree::alignment (const vector<State_type>& state_type, const set<int>& paired_states, const Named_profile& npx, const Named_profile& npy) const
{
  if (size() == 0)
    {
      Pair_CFG_alignment align (npx, npy);
      return align;
    }
  return front().alignment (*this, state_type, paired_states, npx, npy);
}

Pair_CFG_alignment Pair_CFG_parse_tree::alignment (const vector<State_type>& state_type, const Named_profile& npx, const Named_profile& npy) const
{
  const set<int> paired_states = Pair_CFG_branch::get_paired_states (state_type);
  return alignment (state_type, paired_states, npx, npy);
}

Pair_CFG_alignment::Pair_CFG_alignment (const Named_profile& npx, const Named_profile& npy)
  : npx (npx), npy (npy)
{
  xseqlen = npx.size();
  yseqlen = npy.size();
}

sstring RNA_pair_path::xfold_ungapped() const
{
  sstring fold;
  for_const_contents (sstring, xfold, c)
    if (*c != GAP_CHAR)
      fold.push_back (*c);
  return fold;
}

sstring RNA_pair_path::yfold_ungapped() const
{
  sstring fold;
  for_const_contents (sstring, yfold, c)
    if (*c != GAP_CHAR)
      fold.push_back (*c);
  return fold;
}

int RNA_pair_path::xfold_ungapped_len() const
{
  int len = 0;
  for_const_contents (sstring, xfold, c)
    if (*c != GAP_CHAR)
      ++len;
  return len;
}

int RNA_pair_path::yfold_ungapped_len() const
{
  int len = 0;
  for_const_contents (sstring, yfold, c)
    if (*c != GAP_CHAR)
      ++len;
  return len;
}

Pairwise_path RNA_pair_path::pairwise_path (bool global_pad) const
{
  if (xfold.size() != yfold.size())
    THROWEXPR ("Gapped fold strings have different lengths: X='" << xfold << "', Y='" << yfold << "'");

  Pairwise_path path;
  if (global_pad)
    {
      for (int i = 0; i < xstart; ++i) path.append_column (1, 0);
      for (int i = 0; i < ystart; ++i) path.append_column (0, 1);
    }
  for (int i = 0; i < (int) xfold.size(); ++i)
    path.append_column (xfold[i] != GAP_CHAR, yfold[i] != GAP_CHAR);
  if (global_pad)
    {
      for (int i = xstart + xfold_ungapped_len(); i < xseqlen; ++i) path.append_column (1, 0);
      for (int i = ystart + yfold_ungapped_len(); i < yseqlen; ++i) path.append_column (0, 1);
    }
  return path;
}

void RNA_pair_path::add_pairwise_path (Pair_envelope& env, bool allow) const
{
  const Pairwise_path path = pairwise_path (TRUE);
  env.add_pairwise_path (path, allow);
}

Local_fold_string RNA_pair_path::local_xfold() const
{
  return Local_fold_string (xfold_ungapped(), xstart, xseqlen);
}

Local_fold_string RNA_pair_path::local_yfold() const
{
  return Local_fold_string (yfold_ungapped(), ystart, yseqlen);
}

Stockade Pair_CFG_alignment::stockade (bool use_NSE) const
{
  // get pairwise path
  const Pairwise_path path = pairwise_path (FALSE);
  const int xlen = path.count_steps_in_row(0);
  const int ylen = path.count_steps_in_row(1);
  // create Stockade
  Stockade stock (2);
  // initialise Named_profiles
  stock.np[0] = npx.subseq (xstart, xlen);
  stock.np[1] = npy.subseq (ystart, ylen);
  // update names in Stockade
  stock.align.row_name[0] = stock.np[0].name;
  stock.align.row_name[1] = stock.np[1].name;
  if (use_NSE)
    {
      stock.align.row_name[0] << '/' << xstart << '-' << xstart+xlen-1;	
      stock.align.row_name[1] << '/' << ystart << '-' << ystart+ylen-1;
    }
  stock.align.update_row_index();
  // set alignment path
  stock.align.path = path;
  // set fold strings
  stock.align.set_gr_annot (stock.align.row_name[0], Stockholm_secondary_structure_tag, xfold);
  stock.align.set_gr_annot (stock.align.row_name[1], Stockholm_secondary_structure_tag, yfold);
  // return Stockade
  return stock;
}

void Pair_CFG_alignment::show (ostream& o) const
{
  save_flags (o);
  left_align (o);

  if (xfold.size() != yfold.size()) THROWEXPR ("Alignment X- and Y-fold lengths don't match");

  sstring gappedx (xfold.size());
  sstring gappedy (yfold.size());
  int i, xpos, ypos;

  for (i = 0, xpos = xstart; i < (int) xfold.size(); ++i)
    gappedx[i] = xfold[i] == GAP_CHAR ? GAP_CHAR : npx.seq[xpos++];

  for (i = 0, ypos = ystart; i < (int) yfold.size(); ++i)
    gappedy[i] = yfold[i] == GAP_CHAR ? GAP_CHAR : npy.seq[ypos++];

  sstring ss_cons (xfold.size());
  sstring ps_cons (xfold.size());
  for (i = 0; i < (int) xfold.size(); ++i)
    {
      ps_cons[i] = gappedx[i] == gappedy[i] ? gappedx[i] : '.';
      ss_cons[i] = is_lchar(xfold[i]) && is_lchar(yfold[i]) ? FOLD_LCHAR : (is_rchar(xfold[i]) && is_rchar(yfold[i]) ? FOLD_RCHAR : NOFOLD_CHAR);
    }

  sstring xname, yname, bits, xss, yss, ss_cons_name, ps_cons_name;
  xname << npx.name << '/' << xstart+1 << '-' << xpos;
  yname << npy.name << '/' << ystart+1 << '-' << ypos;
  bits << Stockholm_file_annotation << ' ' << Stockholm_bit_score_tag;
  xss << Stockholm_sequence_column_annotation << ' ' << xname << ' ' << Stockholm_secondary_structure_tag;
  yss << Stockholm_sequence_column_annotation << ' ' << yname << ' ' << Stockholm_secondary_structure_tag;
  ps_cons_name << Stockholm_column_annotation << ' ' << StockholmConsensus(Stockholm_primary_sequence_tag);
  ss_cons_name << Stockholm_column_annotation << ' ' << StockholmConsensus(Stockholm_secondary_structure_tag);
  const int name_len = max (max (xss.size(), yss.size()), max (ss_cons_name.size(), bits.size()));

  o << "# " << Stockholm_format_identifier << " " << Stockholm_version_identifier << "\n";

  o.width (name_len);
  o << xss << " " << xfold << "\n";
  o.width (name_len);
  o << xname << " " << gappedx << "\n";

  o.width (name_len);
  o << ps_cons_name << " " << ps_cons << "\n";

  o.width (name_len);
  o << yname << " " << gappedy << "\n";
  o.width (name_len);
  o << yss << " " << yfold << "\n";

  o.width (name_len);
  o << ss_cons_name << " " << ss_cons << "\n";

  o.width (name_len);
  o << bits << " " << Score2Bits (score) << "\n";

  o << Stockholm_alignment_separator << "\n";

  restore_flags (o);
}

// Elimination of null bifurcations (transformation A->B) and null state paths (transformation B->C).

// returns null Inside probabilities, P(empty_sequence|state), indexed by state (excluding Start & End)
// currently computes these probabilities via a simple iterative lower-bound, heuristically set at 100*N*log(N) iterations, where N is the number of null states
#define EMPTY_PROBS_HEURISTIC 100

#define CFG_NULBIF_SUFFIX ".nulbif"

// B->C: eliminates all null states, factoring paths through null states into direct transitions between emit/bifurcation states
// (null states that are bifurcation targets are preserved, but are left inaccessible except through those bifurcations)
// method call on b_cfg returns c_cfg
#define CFG_ELIM_SUFFIX ".elim"
