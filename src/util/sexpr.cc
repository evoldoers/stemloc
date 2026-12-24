#include <algorithm>

#include "util/sexpr.h"
#include "util/logfile.h"

// amount of context that's printed for missing parenthesis error messages
#define ERR_CONTEXT 40

SExpr::SExpr()
{ }

void SExpr::init (Ptr begin, Ptr end, bool allow_quotes)
{
  // set member vars
  atom.clear();
  child.clear();

  // set up stacks
  stack<SExprIter> ancestral_sexpr;
  stack<Ptr> ancestral_ptr;
  enum State { InAtom, InQuotes, EscapedInQuotes, InComment, Between } state = Between;
  Ptr word_begin;

  // parse text
  for (Ptr ptr = begin; ptr != end; ++ptr)
    {
      // get current SExpr
      SExpr& current (ancestral_sexpr.size() ? *ancestral_sexpr.top() : *this);

      // parse next char
      switch (state)
	{
	case InComment:
	  //	  CLOGERR << "InComment " << *ptr << '\n';
	  if (*ptr == '\n' || *ptr == '\r')
	    state = Between;
	  break;

	case InAtom:
	  //	  CLOGERR << "InAtom " << *ptr << '\n';
	  switch (*ptr)
	    {
	    case ' ':
	    case '\t':
	    case '\n':
	    case '\r':
	    case '\0':
	    case '(':
	    case ')':
	    case ';':
	      current.atom = sstring (word_begin, ptr);
	      pop_or_stop (ancestral_sexpr, ancestral_ptr, ptr, begin);
	      state = Between;
	      --ptr;  // back up and consider this character again
	      break;
	      
	    default:
	      break;
	    }
	  break;

	case InQuotes:
	  //	  CLOGERR << "InQuotes " << *ptr << '\n';
	  if (!allow_quotes)
	    THROWEXPR ("SExpr: This program uses a limited S-expression format in which quoted atoms are not allowed.\nContext '" << get_context (ptr, begin) << "'");
	  current.atom.is_quoted = true;
	  switch (*ptr)
	    {
	    case '\\':
	      state = EscapedInQuotes;
	      break;

	    case '"':
	      state = Between;
	      pop_or_stop (ancestral_sexpr, ancestral_ptr, ptr, begin);
	      break;
	      
	    default:
	      current.atom.push_back (*ptr);
	      break;
	    }
	  break;

	case EscapedInQuotes:
	  //	  CLOGERR << "EscapedInQuotes " << *ptr << '\n';
	  switch (*ptr)
	    {
	    case 'n':
	      current.atom.push_back ('\n');
	      break;

	    case 'r':
	      current.atom.push_back ('\r');
	      break;

	    case 't':
	      current.atom.push_back ('\t');
	      break;

	    default:
	      current.atom.push_back (*ptr);
	      break;
	    }
	  state = InQuotes;
	  break;

	case Between:
	  //	  CLOGERR << "Between " << *ptr << '\n';
	  switch (*ptr)
	    {
	    case ' ':
	    case '\t':
	    case '\n':
	    case '\r':
	    case '\0':
	      break;

	    case '(':
	      current.child.push_back (SExpr());
	      ancestral_sexpr.push (--current.child.end());
	      ancestral_ptr.push (ptr);
	      break;

	    case ')':
	      pop_or_stop (ancestral_sexpr, ancestral_ptr, ptr, begin);
	      break;

	    case ';':
	      state = InComment;
	      break;

	    case '"':
	      state = InQuotes;
	      current.child.push_back (SExpr());
	      ancestral_sexpr.push (--current.child.end());
	      ancestral_ptr.push (ptr);
	      break;

	    default:
	      state = InAtom;
	      word_begin = ptr;
	      current.child.push_back (SExpr());
	      ancestral_sexpr.push (--current.child.end());
	      ancestral_ptr.push (ptr);
	      break;
	    }
	  break;

	default:
	  THROWEXPR("Unreachable");
	  break;
	}
    }

  switch (state)
    {
    case InAtom:
      {
	SExpr& current (*ancestral_sexpr.top());
	current.atom = sstring (word_begin, end);
	pop_or_stop (ancestral_sexpr, ancestral_ptr, end, begin);  // tests if current is valid
      }
      break;

    case InQuotes:
    case EscapedInQuotes:
      THROWEXPR("SExpr: Missing end-quote '\"' at end of S-expression");
      break;

    default:
      break;
    }

  if (ancestral_sexpr.size())
    THROWEXPR ("SExpr: Missing ')' at end of S-expression; corresponding left-bracket context '" << get_context (ancestral_ptr.top(), begin) << "'");
}

void SExpr::pop_or_stop (stack<SExprIter>& sexpr_stack, stack<Ptr>& ptr_stack, Ptr& ptr, Ptr& begin)
{
  if (!sexpr_stack.size())
    THROWEXPR ("SExpr: Missing '(', context '" << get_context (ptr, begin) << "'");
  sexpr_stack.pop();
  ptr_stack.pop();
}

sstring SExpr::get_context (Ptr& ptr, Ptr& begin)
{
  sstring context;
  int context_left;
  Ptr err_ptr;
  bool hide_space = true;
  for (err_ptr = ptr, context_left = ERR_CONTEXT; err_ptr >= begin && context_left > 0; --err_ptr)
    if (isspace (*err_ptr))
      {
	if (!hide_space)
	  context << ' ';
	hide_space = true;
      }
    else
      {
	context << *err_ptr;
	--context_left;
	hide_space = (*err_ptr == '(' || *err_ptr == ')');
      }
  if (err_ptr > begin)
    context << "...";
  reverse (context.begin(), context.end());
  return context;
}

void SExpr::swap (SExpr& sexpr)
{
  ((char_string::basic_string&)atom).swap (sexpr.atom);
  child.swap (sexpr.child);
}

ostream& operator<< (ostream& out, const SExpr& sexpr)
{
  if (sexpr.is_atom())
    out << sexpr.atom;
  else
    {
      bool word_boundary = false;
      for_const_contents (list<SExpr>, sexpr.child, c)
	{
	  if (word_boundary)
	    out << ' ';
	  if (c->is_atom())
	    out << c->atom;
	  else
	    out << '(' << *c << ')';
	  word_boundary = true;
	}
    }
  return out;
}

ostream& operator<< (ostream& out, const SExpr_atom& atom)
{
  if (atom.is_quoted)
    {
      out << '"';
      for_const_contents (sstring, atom, chr)
	switch (*chr)
	  {
	  case '\n':
	    out << "\\n";
	    break;

	  case '\r':
	    out << "\\r";
	    break;

	  case '\t':
	    out << "\\t";
	    break;

	  case '"':
	  case '\\':
	    out << '\\';
	    // fall-through...
	  default:
	    out << *chr;
	    break;
	  }
      out << '"';
    }
  else
    out << (sstring&) atom;
  return out;
}

SExpr_atom& SExpr::tag()
{
  if (is_atom())
    THROWEXPR ("In SExpr (" << *this << "):\nAn atom was encountered where I expected to find a two-element (tag value) list");
  if (is_empty_list())
    THROWEXPR ("In SExpr (" << *this << "):\nAn empty list was encountered where I expected to find a two-element (tag value) list");
  if (!(*this)[0].is_atom())
    THROWEXPR ("In SExpr (" << *this << "):\nAn atom was encountered where I expected to find the tag of a two-element (tag value) list");
  return (*this)[0].atom;
}

SExpr& SExpr::value()
{
  if (is_atom())
    THROWEXPR ("In SExpr (" << *this << "):\nAn atom was encountered where I expected to find a two-element (tag value) list");
  if (is_empty_list())
    THROWEXPR ("In SExpr (" << *this << "):\nAn empty list was encountered where I expected to find a two-element (tag value) list");
  if (!has_value())
    THROWEXPR ("In SExpr (" << *this << "):\nA list of more than two elements was encountered where I expected to find a two-element (tag value) list");
  return (*this) [is_scheme_pair() ? 2 : 1];
}

vector<SExpr*> SExpr::values()
{
  tag();  // as a validation step perform the same tests, and generate the same error messages on failure, as if we had tried to access the tag

  vector<SExpr*> vals;
  SExpr::SExprIter child_iter = child.begin();
  ++child_iter;
  if (is_scheme_pair())
    ++child_iter;
  while (child_iter != child.end())
    {
      vals.push_back (&*child_iter);
      ++child_iter;
    }

  return vals;
}

SExpr* SExpr::find (const sstring& child_tag, int offset)
{
  for_contents (list<SExpr>, child, c)
    if (--offset < 0)
      if (c->has_tag())
	if (c->tag() == child_tag)
	return &*c;
  return 0;
}

SExpr* SExpr::find (const char* child_tag, int offset)
{
  return find (sstring (child_tag), offset);
}

SExpr& SExpr::find_or_die (const sstring& child_tag, int offset)
{
  SExpr* sexpr = find (child_tag, offset);
  if (!sexpr)
    THROWEXPR ("In (" << *this << "):\nI was looking for a two-element (tag value) list where the tag was '" << child_tag << "', but I couldn't find it");
  return *sexpr;
}

SExpr& SExpr::find_or_die (const char* child_tag, int offset)
{
  sstring child_tag_str (child_tag);
  return find_or_die (child_tag_str, offset);
}

vector<SExpr*> SExpr::find_all (const sstring& child_tag, int offset)
{
  vector<SExpr*> matches;
  for_contents (list<SExpr>, child, c)
    if (--offset < 0)
      if (c->has_tag())
	if (c->tag() == child_tag)
	  matches.push_back (&((SExpr&) *c));
  return matches;
}

vector<SExpr*> SExpr::find_all (const char* child_tag, int offset)
{
  return find_all (sstring (child_tag), offset);
}

const SExpr_atom& SExpr::get_atom() const
{
  if (!is_atom())
    THROWEXPR ("In SExpr (" << *this << "):\nI was expecting this to be an atomic expression, but it's a list");
  return atom;
}

vector<sstring> SExpr::atoms_to_strings (int offset)
{
  if (is_atom())
    THROWEXPR ("In SExpr (" << *this << "):\nI was expecting this to be a list expression, but it's an atom");
  vector<sstring> strings;
  for_contents (list<SExpr>, child, c)
    if (--offset < 0)
      {
	if (!c->is_atom())
	  THROWEXPR ("In SExpr (" << *this << "):\nI was expecting (" << *c << ") to be an atom, but it's a list");
	strings.push_back (c->atom);
      }
  return strings;
}

SExpr& SExpr::operator[] (int n_child)
{
  const int for_err = n_child;
  SExprIter i;
  for (i = child.begin(); i != child.end() && n_child > 0; --n_child, ++i)
    { }
  if (i == child.end())
    THROWEXPR ("In SExpr (" << *this << "):\nI was expecting this to be a list with at least " << (for_err+1) << " child"<<(for_err==0?"":"ren") << " but I can't find the child at index #" << for_err);
  return *i;
}

SExpr& SExpr::operator() (const sstring& child_tag, int offset)
{
  SExpr* c = find (child_tag, offset);
  if (!c)
    THROWEXPR ("In SExpr (" << *this << "):\nI was looking for a two-element (tag value) list where the tag is " << child_tag << " but I can't find it");
  if (c->child.size() < 2)
    THROWEXPR ("In SExpr (" << *this << "):\nI was looking for a two-element (tag value) list where the tag is " << child_tag << " but all I found was a (" << child_tag << ") with no value");
  if (c->child.size() > 2)
    CLOGERR << "WARNING -- in SExpr (" << *this << "):\nWARNING -- I was looking for a two-element (tag value) list where the tag was '" << child_tag << "' but instead I found a list with >2 elements and multiple values (tag value1 value2...) so I'm just looking at value1\n";
  return c->value();
}

SExpr& SExpr::operator() (const char* child_tag, int offset)
{

  return (*this) (sstring (child_tag), offset);
}

bool SExpr::operator== (const SExpr& sexpr) const
{
  if (is_atom())
    return sexpr.is_atom() && atom == sexpr.atom;
  return sexpr.is_list() && child == sexpr.child;
}

bool SExpr::operator!= (const SExpr& sexpr) const
{
  return !(*this == sexpr);
}

SExpr_file::SExpr_file (const char* filename, bool allow_quotes)
{
  if (filename)
    read_text_from_file (filename);
  else
    read_text_from_stdin();
  parse_text(allow_quotes);
}

void SExpr_file::read_text_from_file (const char* filename)
{
  ifstream in (filename);
  if (!in)
    THROWEXPR ("SExpr_file: input file '" << filename << "' not found");
  read_text_from_stream (in);
}

void SExpr_file::read_text_from_stream (istream& in)
{
  sstring s;
  while (in && !in.eof())
    {	
      s.getline (in);
      text << s;
    }
}

void SExpr_file::read_text_from_stdin()
{
  CLOGERR << "[waiting for S-expression on standard input]\n";
  read_text_from_stream (cin);
}

void SExpr_file::parse_text(bool allow_quotes)
{
  sexpr.init (text.begin(), text.end(), allow_quotes);
}

