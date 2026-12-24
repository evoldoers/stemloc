#include "util/vector_output.h"
#include "util/map_keys.h"

// templated method code for "transmat.h"

template <class T, class T_matrix>
void Transition_matrix<T,T_matrix>::show_transitions (ostream& o) const
{
  int old_prec = o.precision(3);
  save_flags (o);
  right_align (o);

  const int w = element_width();
  const int s = 5;   // width of state names in transition matrix

  o << "Transition matrix " << element_descriptor() << ":\n";
  o.width(s);
  o << "State" << " ";
  for (int i = 0; i < tm_states(); i++) { o.width(w); o << i; o << " "; }
  o.width(w);
  o << Grammar_end_state_name << "\n";
  o.width(s);
  o << Grammar_start_state_name << " ";
  for (int i = 0; i < tm_states(); i++) { o.width(w); show_element(start[i],o); o << " "; }
  o.width(w);
  show_element(start_to_end(),o);
  o << "\n";
  for (int i = 0; i < tm_states(); i++)
    {
      o.width(s);
      o << i << " ";
      for (int j = 0; j < tm_states(); j++) { o.width(w); show_element(transition(i,j),o); o << " "; }
      o.width(w);
      show_element(end[i],o);
      o << "\n";
    }
  restore_flags (o);
  o.precision (old_prec);
}

template <class TScoreMatrix>
vector<vector<int> > Transition_methods::selected_outgoing_states (const TScoreMatrix& ts, const vector<int>& selection)
{
  vector<vector<int> > result (ts.tm_states(), vector<int>());
  for (int i = 0; i < ts.tm_states(); ++i)
    for_const_contents (vector<int>, selection, j)
      if (ts.transition(i,*j) > -InfinityScore)
	result[i].push_back(*j);
  return result;
}

template <class TScoreMatrix>
vector<vector<int> > Transition_methods::selected_incoming_states (const TScoreMatrix& ts, const vector<int>& selection)
{
  vector<vector<int> > result (ts.tm_states(), vector<int>());
  for (int j = 0; j < ts.tm_states(); ++j)
    for_const_contents (vector<int>, selection, i)
      if (ts.transition(*i,j) > -InfinityScore)
	result[j].push_back(*i);
  return result;
}

// functor to compare second elements of two pair<int,int>'s
struct CompareSecondIntInPair
{ bool operator() (pair<int,int> a, pair<int,int> b) const { return a.second < b.second; } };

// topological sort
template <class TScoreMatrix>
vector<int> Transition_methods::topological_sort (const TScoreMatrix& ts, const vector<int>& null_states, bool suppress_cycle_warning)
{
  // this code was written to do topological sorts of null states
  // so the word "null" crops up a lot in the variable namespace
  // and i can't be bothered to change it

  // the topological sort algorithm looks like this:
  // while not done
  //  if the graph is empty, then we're done (exit the loop)
  //  pick a node with no predecessors
  //  if no such node exists , then the graph is cyclic (exit the loop)
  //  output that node (number that node)
  //  delete that node from the graph
  // end while

  // find sources and sinks
  vector<int> sources (ts.states(), (int) 0);
  vector<vector<int> > sinks (ts.states());
  for_const_contents (vector<int>, null_states, src)
    for_const_contents (vector<int>, null_states, dest)
    if (*src != *dest && ts.transition (*src, *dest) > -InfinityScore)
      {
	++sources[*dest];
	sinks[*src].push_back (*dest);
      }

  // initialize results and unsorted queue
  vector<int> sorted;  // sorted nodes
  set<int> unsorted (null_states.begin(), null_states.end());  // remaining nodes

  // main loop
  while (unsorted.size())
    {
      // check for nodes with no unsorted predecessors
      bool found_node = false;
      int node;
      for_const_contents (set<int>, unsorted, n)
	if (sources[*n] == 0)
	  {
	    node = *n;
	    found_node = true;
	    break;
	  }

      // bail if no node found
      if (!found_node)
	break;

      // store the node
      sorted.push_back (node);

      // delete node from graph
      unsorted.erase (node);
      for_const_contents (vector<int>, sinks[node], dest)
	--sources[*dest];
    }

  // check for null cycles
  if (unsorted.size())
    {
      CLOGERR << "Warning: found null cycle(s) during topological sort. Some parses may be missed!\n";
      if (CTAGGING(5,TOPSORT TOPSORT_CYCLE))
	{
	  CL << "Remaining transitions in topological sort graph:\n";
	  for_const_contents (set<int>, unsorted, src)
	    {
	      CL << *src << " ->";
	      for_const_contents (vector<int>, sinks[*src], dest)
		if (unsorted.find(*dest) != unsorted.end())
		  CL << ' ' << *dest;
	      CL << '\n';
	    }
	}
      // put all remaining nodes onto the sorted list
      for_const_contents (set<int>, unsorted, n)
	sorted.push_back (*n);
    }

  // print log message
  if (CTAGGING(0,TOPSORT))
    CL << "Topological sort order of states: (" << sorted << ")\n";

  // return
  return sorted;
}
