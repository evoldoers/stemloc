#include "seq/psexpr.h"
#include "seq/pkeywords.h"

using std::fixed;

PFunc_builder::SymIndex::SymIndex (const char* st)
  : map<sstring,int>(),
    symbol_type (st)
{ }

int PFunc_builder::SymIndex::operator() (const sstring& key, const SExpr& containing_sexpr) const
{
  map<sstring,int>::const_iterator iter = find (key);
  if (iter == end())
    THROWEXPR ("In (" << containing_sexpr << "):\n" << symbol_type << ' ' << key << " not declared");
  return iter->second;
}

void PFunc_builder::assert_valid_token (const sstring& atom, const SExpr& sexpr)
{
  if (atom.size() != 1)
    THROWEXPR ("In (" << sexpr << "):\nBad alphabet token '" << atom << "' (alphabet tokens must be single characters)");
}

sstring PFunc_builder::token_list_to_string (SExpr& token_list, int offset)
{
  const vector<sstring> toks = token_list.atoms_to_strings (offset);
  for_const_contents (vector<sstring>, toks, tok)
    assert_valid_token (*tok, token_list);
  return sstring::join (toks, "");
}

sstring PFunc_builder::score_sexpr (FScore sc)
{
  sstring s;
  if (sc <= -InfinityScore)
    s << PK_INFINITE;
  else if (sc == 0)
    s << 0;
  else
    s << -FScore2Bits (sc);
  return s;
}

void PFunc_builder::pscores2stream (ostream& out, const PScores& pscores, const char* tag, const vector<int>& pgroups_to_show, const char* indent)
{
  if (pgroups_to_show.size())
    {
      out << indent << '(' << SExpr_atom(tag) << '\n';
      for_const_contents (vector<int>, pgroups_to_show, g)
	{
	  out << indent << " (";
	  for (int v = 0; v < pscores.group_size(*g); ++v)
	    {
	      if (v > 0)
		out << '\n' << indent << "  ";
	      out << '(' << SExpr_atom(pscores.group_suffix[*g][v]) << ' ' << score_sexpr (pscores[PVar(*g,v)]) << ')';
	    }
	  out << ")\n";
	}
      out << indent << " )  ;; end " << tag << '\n';
    }
}

void PFunc_builder::pfunc2stream (ostream& out, const PScores& pscores, const PFunc& pfunc)
{
  pfunc.show (out, &pscores.group_suffix, true);
}

void PFunc_builder::init_pgroups (PScores& pscores, SymPVar& sym2pvar, SExpr& grammar_sexpr, const char* tag, set<int>* mutable_pgroups)
{
  const vector<SExpr*> all_sexpr = grammar_sexpr.find_all (tag);
  for_const_contents (vector<SExpr*>, all_sexpr, sexpr)
    {
      const vector<SExpr*> all_child_sexpr = (*sexpr)->values();
      for_const_contents (vector<SExpr*>, all_child_sexpr, c_sexpr)
	init_pgroup (pscores, sym2pvar, **c_sexpr, mutable_pgroups);
    }
}

PGroup PFunc_builder::init_pgroup (PScores& pscores, SymPVar& sym2pvar, SExpr& pgroup_sexpr, set<int>* mutable_pgroups)
{
  // a group is a list of (name value) pairs; a bare (name value) is a common slip, so name the fix
  if (pgroup_sexpr.is_atom() || pgroup_sexpr.child.empty())
    THROWEXPR ("In (" << pgroup_sexpr << "):\nA parameter group is a list of (name value) pairs, such as ((p 1) (q 1))");
  if (pgroup_sexpr.child.size() >= 2 && pgroup_sexpr[0].is_atom() && pgroup_sexpr[1].is_atom())
    THROWEXPR ("In (" << pgroup_sexpr << "):\nA parameter group is a list of (name value) pairs: write ((" << pgroup_sexpr[0].atom << ' ' << pgroup_sexpr[1].atom << ")) for a group of one");

  // get all param names & values
  vector<sstring> suffix;
  vector<FScore> score;
  for_contents (list<SExpr>, pgroup_sexpr.child, child_iter)
    {
      if (child_iter->is_atom() || child_iter->child.size() != 2 || !(*child_iter)[0].is_atom() || !(*child_iter)[1].is_atom())
	THROWEXPR ("In (" << pgroup_sexpr << "):\nExpected a (name value) pair, found " << *child_iter);
      suffix.push_back (child_iter->tag());
      const sstring dbl_string = child_iter->value().get_atom();
      const FScore sc = dbl_string == sstring (PK_INFINITE)
	? -InfinityScore
	: -Bits2FScore (dbl_string.to_double_strict ("Parameter value is not a number"));
      score.push_back (sc);
    }

  // populate PScores object
  PGroup g = pscores.new_group (suffix.size(), 0, suffix);
  for (int v = 0; v < (int) score.size(); ++v)
    {
      if (sym2pvar.find (suffix[v]) != sym2pvar.end())
	THROWEXPR ("Multiple definitions for parameter " << suffix[v]);
      pscores[g[v]] = score[v];
      sym2pvar[suffix[v]] = g[v];
    }

  // add to mutable_pgroups
  if (mutable_pgroups)
    mutable_pgroups->insert (g.group_idx);

  // return
  return g;
}

const sstring plus_string("+"), times_string("*"), div_string("/"), const_string (PK_CONST), pow_string ("^");
PFunc PFunc_builder::init_pfunc (const SymPVar& sym2pvar, SExpr& pfunc_sexpr, int offset)
{
  if (CTAGGING(-2,INIT_PFUNC))
    CL << "Parsing PFunc S-expression: " << pfunc_sexpr << '\n';

  PFunc f;
  if (pfunc_sexpr.is_atom())
    {
      // handle constants
      SymPVar::const_iterator sym2pvar_iter = sym2pvar.find (pfunc_sexpr.get_atom());
      if (sym2pvar_iter != sym2pvar.end())
	f = sym2pvar_iter->second;
      else
	f = pfunc_sexpr.get_atom().to_nonneg_double_strict ("Undefined parameter or malformed expression");
    }
  else
    {
      // handle exponentiation
      if (pfunc_sexpr.child.size() == 3
	  && pfunc_sexpr[1].is_atom()
	  && pfunc_sexpr[1].atom == pow_string
	  && pfunc_sexpr[2].is_atom())
	{
	  const PFunc h = init_pfunc (sym2pvar, pfunc_sexpr[0], 0);
	  const double exponent = pfunc_sexpr[2].atom.to_double_strict ("Exponent is not a numeric constant");
	  f = PFunc (h, exponent);
	}
      else
	{
	  // process other types of expression
	  PFunc g;
	  bool div = false;
	  SExprIter child_iter = pfunc_sexpr.child.begin();
	  while (offset-- > 0)
	    ++child_iter;
	  for (; child_iter != pfunc_sexpr.child.end(); ++child_iter)
	    {
	      if (child_iter->is_atom() && child_iter->atom == plus_string)
		{
		  // +
		  if (div)
		    THROWEXPR ("Bad binary arithmetic operator sequence (/+) in S-expression " << pfunc_sexpr);
		  if (f.is_null())
		    f = g;
		  else if (!g.is_null())
		    f += g;
		  g = PFunc();
		}
	      else if (child_iter->is_atom() && child_iter->atom == times_string)
		{
		  // *
		  if (div)
		    THROWEXPR ("Bad binary arithmetic operator sequence (/*) in S-expression " << pfunc_sexpr);
		  // ignore multiplication signs
		}
	      else if (child_iter->is_atom() && child_iter->atom == div_string)
		{
		  // /
		  if (div)
		    THROWEXPR ("Bad binary arithmetic operator sequence (//) in S-expression " << pfunc_sexpr);
		  div = true;
		}
	      else if (child_iter->is_atom() && child_iter->atom == const_string)
		{
		  // #
		  if (++child_iter == pfunc_sexpr.child.end())
		    THROWEXPR ("Isolated '" << const_string << "' in S-expression " << pfunc_sexpr);

		  // inert PVar
		  PFunc h = init_pfunc (sym2pvar, *child_iter, 0);
		  h.make_inert();
	      
		  // default: multiply
		  g = g.is_null() ? h : (div ? g/h : g*h);
		  div = false;
		}
	      else if (child_iter->is_atom() && child_iter->atom == pow_string)
		{
		  THROWEXPR ("In " << pfunc_sexpr << ":\nExponents must appear in the form (F ^ C) where F is a function and C is a constant\nFurthermore, if F is a nontrivial function, it must itself be enclosed by parentheses");
		}
	      else
		{
		  // default: multiply
		  const PFunc h = init_pfunc (sym2pvar, *child_iter, 0);
		  g = g.is_null() ? h : (div ? g/h : g*h);
		  div = false;
		}
	    }
	  if (f.is_null())
	    f = g;
	  else if (!g.is_null())
	    f += g;
	}
    }

  if (CTAGGING(-2,INIT_PFUNC))
    {
      CL << "Returning PFunc: ";
      f.show (CL);
      CL << '\n';
    }

  return f;
}
