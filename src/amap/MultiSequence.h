////////////////////////////////////////////////////////////////
// MultiSequence.h
//
// Utilities for reading/writing multiple sequence data.
/////////////////////////////////////////////////////////////////

#ifndef MULTISEQUENCE_H
#define MULTISEQUENCE_H

#include <cctype>
#include <string>
#include <fstream>
#include <iostream>
#include <sstream>
#include <algorithm>
#include <set>

#include "amap/SafeVector.h"
#include "amap/Sequence.h"

#include "seq/biosequence.h"
#include "seq/stockholm.h"

/////////////////////////////////////////////////////////////////
// MultiSequence
//
// Class for multiple sequence alignment input/output.
/////////////////////////////////////////////////////////////////

class MultiSequence {

  SafeVector<Sequence *> *sequences;

 public:

  /////////////////////////////////////////////////////////////////
  // MultiSequence::MultiSequence()
  //
  // Default constructor.
  /////////////////////////////////////////////////////////////////

  MultiSequence () : sequences (NULL) {}

  /// Convert a FASTA_sequence_database into a MultiSequence object.
  // RKB -- 2/9/08
  MultiSequence (const FASTA_sequence_database& seq_db)
    {

      // read in the info from the seq_db and store it like MultiSequence wants
      SafeVector<SafeVector<char> *> seqData;
      SafeVector<string> seqNames;
      SafeVector<int> seqLengths;
      for (int i = 0; i < (int) seq_db.size(); ++i)
	{
	  Named_profile np = *seq_db.index.profile[i];
	  seqData.push_back (new SafeVector<char>());
	  seqData[i]->push_back ('@');
	  for (int j = 0; j < (int) np.seq.size(); ++j)
	    seqData[i]->push_back ((char) np.seq[j]);
	  seqNames.push_back (np.name);
	  seqLengths.push_back ((int) np.size());
	}

      // now initialize a MultiSequence object
      sequences = new SafeVector<Sequence *>;
      for (int i = 0; i < (int) seqNames.size(); i++){
	if (seqLengths[i] == 0){
	  cerr << "ERROR: Sequence of zero length!" << endl;
	  exit (1);
	}
	Sequence *seq = new Sequence (seqData[i], seqNames[i], seqLengths[i], i, i);
	sequences->push_back (seq);
      }
    }

  /// Convert MultiSequence alignment to Stockade object.
  // Must be a Stockade object so that it stores its own Named_profile's.
  // RKB 3/8/08
  Stockade GetStockade() {

    Stockade stockade (GetNumSequences(), GetSequence (0)->GetLength());
    for (int r = 0; r < GetNumSequences(); ++r)
      {
	Sequence* seq = GetSequence (r);
	stockade.align.row_name[r] = stockade.np[r].name = seq->GetHeader();
	stockade.align.prof[r] = &stockade.np[r].prof_sc;
	
	// build the new (ungapped) Biosequence and align.path.row to store alignment information
	// (align.path.row (r)[col] specifies whether or not the seq in row r has an aligned residue in column col)
	Biosequence ungapped;
	for (int col = 0; col < stockade.align.columns(); ++col)
	  {
	    char ch = seq->GetPosition (col+1); // Sequence's have 1-based indexing but Stockholm's have 0-based indexing
	    if (stockade.align.is_gap_char (ch))
	      stockade.align.path.row (r)[col] = false;
	    else
	      {
		stockade.align.path.row (r)[col] = true;
		ungapped.push_back (ch);
	      }
	  }
	stockade.np[r].seq = ungapped;
      }
    stockade.align.update_row_index();
    
    return stockade;
  }

  /////////////////////////////////////////////////////////////////
  // MultiSequence::~MultiSequence()
  //
  // Destructor.  Gets rid of sequence objects contained in the
  // multiple alignment.
  /////////////////////////////////////////////////////////////////

  ~MultiSequence(){

    // if sequences allocated
    if (sequences){

      // free all sequences
      for (SafeVector<Sequence *>::iterator iter = sequences->begin(); iter != sequences->end(); ++iter){
        assert (*iter);
        delete *iter;
        *iter = NULL;
      }

      // free sequence vector
      delete sequences;
      sequences = NULL;
    }
  }

  /////////////////////////////////////////////////////////////////
  // MultiSequence::AddSequence()
  //
  // Add another sequence to an existing sequence list
  /////////////////////////////////////////////////////////////////

  void AddSequence (Sequence *sequence){
    assert (sequence);
    assert (!sequence->Fail());

    // add sequence
    if (!sequences) sequences = new SafeVector<Sequence *>;
    sequences->push_back (sequence);
  }

  /////////////////////////////////////////////////////////////////
  // MultiSequence::GetSequence()
  //
  // Retrieve a sequence from the MultiSequence object.
  /////////////////////////////////////////////////////////////////

  Sequence* GetSequence (int i){
    assert (sequences);
    assert (0 <= i && i < (int) sequences->size());

    return (*sequences)[i];
  }

  /////////////////////////////////////////////////////////////////
  // MultiSequence::GetNumSequences()
  //
  // Returns the number of sequences in the MultiSequence.
  /////////////////////////////////////////////////////////////////

  int GetNumSequences () const {
    if (!sequences) return 0;
    return (int) sequences->size();
  }

};

#endif
