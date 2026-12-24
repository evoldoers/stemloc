#include <functional>
#include <algorithm>

#include "util/macros.h"
#include "seq/alignment.h"
#include "util/logfile.h"

Alignment_path::Alignment_path (int rows, int cols)
  : path_data (rows, Row (cols, (bool) 0))
{ }

void Alignment_path::make_flush()
{
  Row::size_type cmax = 0;
  for (int r = 0; r < rows(); r++) cmax = max (cmax, row(r).size());
  for (int r = 0; r < rows(); r++) row(r).insert (row(r).end(), cmax - row(r).size(), 0);
}

void Alignment_path::erase_columns (int col, int n)
{
  for (int i = 0; i < rows(); i++) row(i).erase (row(i).begin() + col, row(i).begin() + col + n);
}

bool Alignment_path::column_is_empty (int col) const
{
  bool is_empty = 1;
  for (int row = 0; row < rows(); row++)
    if (path_data[row][col]) { is_empty = 0; break; }
  return is_empty;
}

void Alignment_path::erase_empty_columns()
{
  int ncol = 0;
  for (int col = 0; col < columns(); col++)
    if (!column_is_empty (col))
      {
	if (ncol != col)
	  for (int row = 0; row < rows(); row++)
	    path_data[row][ncol] = path_data[row][col];
	++ncol;
      }
  erase_columns (ncol, columns() - ncol);
}

void Alignment_path::insert_rows (int row, int n)
{
  path_data.insert (path_data.begin() + row, n, create_empty_row());
}

void Alignment_path::inc_seq_coords (Sequence_coords& seq_coords, int col) const
{
  if ((int) seq_coords.size() != rows()) THROWEXPR ("Sequence_coords size doesn't match number of rows in alignment");
  for (int i = 0; i < rows(); i++) seq_coords[i] += path_data[i][col];
}

void Alignment_path::compose (const Decomposition& decomp, bool squash_columns, bool transducer_gap_ordering)
{
  int new_rows = 0;
  for_const_contents (Decomposition, decomp, d)
    new_rows = max (new_rows, 1 + max ((*d).first.first, (*d).first.second));

  vector<Row_index_set> children (new_rows, Row_index_set());
  vector<bool>          has_child  (new_rows, (bool) 0);
  vector<bool>          has_parent (new_rows, (bool) 0);
  Row_pair_cursor       cursor;
  Alignment_path        buffer (new_rows);

  // identify "root" nodes (i.e. unparented ones)
  //
  for_const_contents (Decomposition, decomp, d)
    {
      int parent = (*d).first.first, child = (*d).first.second;
      children[parent].push_back (child);
      has_child[parent] = has_parent[child] = 1;
      cursor[(*d).first] = -1;
    }

  // if transducer_gap_ordering is true, then sort all children[] vectors in reverse
  for_contents (vector<Row_index_set>, children, c)
    {
      sort (c->begin(), c->end());
      if (transducer_gap_ordering)
	reverse (c->begin(), c->end());
    }

  // advance through each "root" sequence
  //
  for (int r = 0; r < buffer.rows(); r++)
    if (has_child[r] && !has_parent[r])
      while (buffer.add_child_step_to_buffer (Row_pair(-1,r), decomp, children, squash_columns, cursor)) {}

  // check that every cursor is at the end of its path
  //
  for_const_contents (Decomposition, decomp, d)
    {
      int s;
      if ((s = (*d).second.columns() - cursor[(*d).first]) != 0)
	{
	  verify_decomposition (decomp);  // see if we can pin down the error
	  sstring e;
	  e << "During alignment composition, pairwise cursor for rows " << (*d).first.first << " and " << (*d).first.second << " was " << s << " columns short of the end of the row";
	  THROW Standard_exception (e);
	}
    }

  buffer.make_flush();
  path_data.swap (buffer.path_data);
}

void Alignment_path::verify_decomposition (const Decomposition& decomp)
{
  map<int,int> row_len;
  for_const_contents (Decomposition, decomp, di)
    {
      const Row_pair& row_pair = di->first;
      const Alignment_path& path = di->second;
      if (path.rows() != 2) THROWEXPR ("Bad path for row pair (" << row_pair.first << "," << row_pair.second << ")\n");

      const int row0 = row_pair.first;
      const int row1 = row_pair.second;

      const int row0_len = path.count_steps_in_row (0);
      const int row1_len = path.count_steps_in_row (1);

      map<int,int>::iterator i0 = row_len.find (row0);
      map<int,int>::iterator i1 = row_len.find (row1);

      if (i0 != row_len.end())
	{
	  if (i0->second != row0_len)
	    THROWEXPR ("Inconsistent lengths for row " << row0 << " (" << i0->second << ", " << row0_len << ")");
	}
      else
	row_len[row0] = row0_len;

      if (i1 != row_len.end())
	{
	  if (i1->second != row1_len)
	    THROWEXPR ("Inconsistent lengths for row " << row1 << " (" << i1->second << ", " << row1_len << ")");
	}
      else
	row_len[row1] = row1_len;
    }
}

bool Alignment_path::advance_cursor_to_next_parent_step (const Row_pair& pair, const Decomposition& decomp, const vector<Row_index_set>& children, bool squash_columns, Row_pair_cursor& cursor, Nascent_column& col_data)
{
  const int             child   = pair.second;
  const Alignment_path& ppath   = (*decomp.find(pair)).second;
  int&                  pcursor = cursor[pair];

  while (1)
    {
      //      CLOG(1) << "p" << parent << ":" << pcursor << " ";

      if (++pcursor == ppath.columns())                                                                   // is final column
	{
	  advance_child_dependent_cursors (pair, decomp, children, squash_columns, cursor, col_data);
	  break;
	}
      
      bool parent_flag = ppath[0][pcursor];
      bool child_flag  = ppath[1][pcursor];

      if (child_flag && !parent_flag)                                                                     // is an insertion
	add_child_step_to_buffer (pair, decomp, children, squash_columns, cursor);

      if (child_flag && parent_flag)                                                                      // is a match
	advance_child_dependent_cursors (pair, decomp, children, squash_columns, cursor, col_data);

      if (parent_flag) { col_data[child] = child_flag; break; }
    }

  return pcursor < ppath.columns();
}

bool Alignment_path::advance_child_dependent_cursors (const Row_pair& pair, const Decomposition& decomp, const vector<Row_index_set>& children, bool squash_columns, Row_pair_cursor& cursor, Nascent_column& col_data)
{
  const int child  = pair.second;
  
  bool found_dependents        = 0;
  bool dependents_still_active = 0;

  //  CLOG(1) << "c" << child << "(";
  
  for_const_contents (Row_index_set, children[child], c)
    {
      Row_pair child_pair (child, *c);
      if (decomp.find (child_pair) != decomp.end())
	{
	  found_dependents = 1;
	  if (advance_cursor_to_next_parent_step (child_pair, decomp, children, squash_columns, cursor, col_data))
	    dependents_still_active = 1;
	}
    }

  //  CLOG(1) << ")";
  
  return !found_dependents || dependents_still_active;}

bool Alignment_path::add_child_step_to_buffer (const Row_pair& pair, const Decomposition& decomp, const vector<Row_index_set>& children, bool squash_columns, Row_pair_cursor& cursor)
{
  const int parent = pair.first;
  const int child  = pair.second;

  Nascent_column col_data;
  col_data[child] = 1;
  if (parent != -1) col_data[parent] = 0;

  //  CLOG(1) << "b" << child << ":" << cursor[pair] << " ";
  
  bool ok = advance_child_dependent_cursors (pair, decomp, children, squash_columns, cursor, col_data);
  if (ok)
    {
      Row::size_type col = 0;
      for (int row = 0; row < rows(); row++)
	if (!squash_columns || col_data.find(row) != col_data.end())
	  col = max (col, path_data[row].size());
      
      for (int row = 0; row < rows(); row++)
	if (col_data.find(row) != col_data.end())
	  {
	    path_data[row].insert (path_data[row].end(), col + 1 - path_data[row].size(), 0);
	    path_data[row].back() = col_data[row];
	  }
	else if (!squash_columns)
	  {
	    path_data[row].insert (path_data[row].end(), col + 1 - path_data[row].size(), 0);
	    path_data[row].back() = 0;
	  }
    }
  return ok;
}

void Alignment_path::show (ostream& o, const vector<sstring>& row_names) const
{
  if ((int) row_names.size() != rows())
    THROW Standard_exception ("While trying to show an Alignment_path: row_names vector size mismatch");

  sstring::size_type max_name_len = 0;
  for (int r = 0; r < rows(); r++) max_name_len = max (max_name_len, row_names[r].size());

  for (int r = 0; r < rows(); r++)
    {
      o << row_names[r];
      for (int pad = (int) row_names[r].size(); pad < (int) max_name_len+1; pad++) o << ' ';
      for (int col = 0; col < (int) row(r).size(); col++) o << (path_data[r][col] ? '*' : '-');
      o << "\n";
    }
}

Pairwise_path::Pairwise_path() : Alignment_path (2)
{ }

Pairwise_path::Pairwise_path (const Alignment_path& path) : Alignment_path (path)
{
  if (rows() != 2) THROW Standard_exception ("Attempt to construct a Pairwise_path with rows != 2");
}

Pairwise_path::Pairwise_path (const Alignment_path& path, int row0, int row1, bool collapse_empty_columns) : Alignment_path (0)
{
  path_data.reserve (2);
  path_data.push_back (path.row(row0));
  path_data.push_back (path.row(row1));
  if (collapse_empty_columns) erase_empty_columns();
}

void Alignment_path::Output_mask::initialise_global (const Alignment_path& path)
{
  last_match = first_match = Sequence_coords (path.rows(), 0);
  for (int row = 0; row < path.rows(); ++row)
    {
      const int s = path.count_steps_in_row (row);
      if (s >= 0)
	last_match[row] = s - 1;
      else
	first_match[row] = last_match[row] = -1;
    }
  printable_columns.clear();
  for (int col = 0; col < path.columns(); ++col)
    printable_columns.push_back (col);
}

void Alignment_path::Output_mask::initialise_local (const Alignment_path& path)
{
  // initialise vectors
  last_match = first_match = Sequence_coords (path.rows(), -1);
  printable_columns.clear();

  // first pass: fill first_match[] and last_match[]
  Alignment_path::Sequence_coords seq_coords (path.create_seq_coords());
  Alignment_path::Row_index_set match_rows;
  match_rows.reserve (path.rows());
  for (int col = 0; col < path.columns(); ++col)
    {
      // first count matches in this column
      match_rows.clear();
      for (int row = 0; row < path.rows(); ++row)
	if (path (row, col))
	  match_rows.push_back (row);
      // now update rows involved in matches
      if (match_rows.size() > 1)
	for_const_contents (Alignment_path::Row_index_set, match_rows, row)
	  if (path (*row, col))
	    {
	      last_match[*row] = seq_coords[*row];
	      if (first_match[*row] < 0)
		first_match[*row] = seq_coords[*row];
	    }
      // increment sequence coords
      path.inc_seq_coords (seq_coords, col);
    }

  // second pass: set printable_columns[]
  update_printable_columns (path);
}

void Alignment_path::Output_mask::update_printable_columns (const Alignment_path& path)
{
  printable_columns.clear();
  Alignment_path::Sequence_coords seq_coords (path.create_seq_coords());
  for (int col = 0; col < path.columns(); ++col)
    {
      for (int row = 0; row < path.rows(); ++row)
	if (path (row, col))
	  {
	    const int f = first_match[row];
	    const int l = last_match[row];
	    const int c = seq_coords[row];
	    if (f >= 0 && c >= f && c <= l)
	      {
		printable_columns.push_back (col);
		break;
	      }
	  }
      path.inc_seq_coords (seq_coords, col);
    }
}

void Alignment::set_gap_chars (const sstring& gap_chars)
{
  if (gap_chars.size() == 0)
    THROWEXPR ("Must have at least one gap character");
  primary_gap_char = ((sstring&)gap_chars).front();  // cast away const
  char_is_gap = vector<int> (256, (int) 0);   // caution: hardwired 256!
  for_const_contents (sstring, gap_chars, gc)
    char_is_gap[*gc] = 1;
}

sstring Alignment::get_gap_chars()
{
  sstring gc (1, (char) primary_gap_char);
  for (unsigned char c = 0; c < (unsigned char) char_is_gap.size(); ++c)
    if (is_gap_char(c) && c != primary_gap_char)
      gc.push_back(c);
  return gc;
}

Alignment_initializer::Alignment_initializer()
{
  Alignment::set_gap_chars (sstring (DEFAULT_GAP_CHARS));
}

char Alignment::primary_gap_char = '\0';
vector<int> Alignment::char_is_gap (256, (int) 0);  // caution: hardwired 256!
Alignment_initializer singleton_alignment_initializer;

void Alignment::write_MUL (ostream& out, const Alphabet& alphabet, const sstring* column_labels, bool print_empty_rows) const
{
  if (path.rows() == 0) return;

  save_flags (out);
  out.setf (ios::left, ios::adjustfield);

  sstring::size_type max_name_width = 0;
  for (int r = 0; r < rows(); r++)
    max_name_width = max (max_name_width, row_name[r].size());

  if (column_labels != 0)
    {
      sstring rf ("#=RF");
      max_name_width = max (max_name_width, rf.size());
      out.width (max_name_width + 1);
      out << rf;
      out << *column_labels << "\n";
    }
  
  const Symbol_score_map wildcard_score_map = alphabet.flat_score_map (0);
  const char wildcard_char = alphabet.score2char (wildcard_score_map);
  for (int row = 0; row < path.rows(); row++)
    if (print_empty_rows || path.count_steps_in_row(row))  // omit empty rows, unless so requested
      {
	out.width (max_name_width + 1);
	out << row_name[row];
	int pos = 0;
	for (int col = 0; col < path.columns(); col++)
	  {
	    out << (path(row,col) ? (prof[row] ? alphabet.score2char((*prof[row])[pos++]) : wildcard_char) : gap_char());
	  }
	out << '\n';
      }
  restore_flags (out);
}

void Alignment::reset (int rows, int cols)
{
  path = Alignment_path (rows, cols);
  prof = vector<const Score_profile*> (rows, (const Score_profile*) 0);
  row_name = vector<sstring> (rows, sstring());
}

Alignment::Alignment (int rows)
  : Named_rows (rows), path (rows), prof (rows, (const Score_profile*) 0) { }

Alignment::Alignment (const Pairwise_path& path, const Named_profile& xseq, const Named_profile& yseq)
  : Named_rows(2), path(path), prof(2)
{
  prof[0] = &xseq.prof_sc;
  prof[1] = &yseq.prof_sc;
  row_name[0] = xseq.name;
  row_name[1] = yseq.name;
}

Named_rows::Named_rows (int rows)
  : row_name (rows, sstring())
{ }
