#ifndef PSEXPR_INCLUDED
#define PSEXPR_INCLUDED

#include "util/sexpr.h"

#include "seq/pvar.h"
#include "seq/pfunc.h"

// class to build PScores, PFunc and Alphabet objects from an S-expression (SExpr)
struct PFunc_builder
{
  // SExprIter
  typedef SExpr::SExprIter SExprIter;

  // symbol-to-index map; throws an exception if operator() called for a nonexistent key
  struct SymIndex : map<sstring,int>
  {
    sstring symbol_type;  // initialized by constructor, used for error message only
    SymIndex (const char* st = "Symbol");
    int operator() (const sstring& key, const SExpr& containing_sexpr) const;
  };

  // symbol-to-PVar map
  typedef map<sstring,PVar> SymPVar;

  // output
  // PScores, PFunc, PCounts
  static void pscores2stream (ostream& out, const PScores& pscores, const char* tag, const vector<int>& pgroups_to_show, const char* indent = "", const PCounts* pcounts = 0, bool use_bitscores = false);

  static void pfunc2stream (ostream& out, const PScores& pscores, const PFunc& pfunc);

  static sstring score_sexpr (FScore sc, bool use_bitscores);

  // input
  // PScores and PFuncs
  static PFunc init_pfunc (const SymPVar& sym2pvar, SExpr& pfunc_sexpr, int offset = 0);
  static PGroup init_pgroup (PScores& pscores, SymPVar& sym2pvar, SExpr& pgroup_sexpr, set<int>* mutable_pgroups = 0, bool force_rate = false, bool disallow_rate = false, bool use_bitscores = false);
  // init_pgroups: mutable_pgroups can be used to record indices of all PGroup's with this tag. Typically this is used to distinguish mutable from constant pgroups (e.g. in xrate)
  static void init_pgroups (PScores& pscores, SymPVar& sym2pvar, SExpr& grammar_sexpr, const char* tag, set<int>* mutable_pgroups = 0, bool force_rate = false, bool disallow_rate = false, bool use_bitscores = false);

  static void assert_valid_token (const sstring& atom, const SExpr& sexpr);

  static sstring token_list_to_string (SExpr& token_list, int offset = 0);
};

#endif /* PSEXPR_INCLUDED */
