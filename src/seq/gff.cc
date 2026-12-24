#include <algorithm>
#include "seq/gff.h"
#include "util/logfile.h"
#include "util/vector_output.h"

Regexp GFF::regexp ("^[^\t]*\t[^\t]*\t[^\t]*\t[^\t]*\t[^\t]*\t[^\t]*\t[^\t]*\t[^\t]*\t[^\t]*$");

NSE::NSE()
  : seqname(), start (0), end (0)
{ }

NSE::NSE (const sstring& name, int start, int end)
  : seqname (name), start (start), end (end)
{ }

istream& operator>> (istream& ins, GFF& gff)
{
  sstring s;
  s.getline (ins);
  gff.initialise (s);
  return ins;
}

GFF::Strand GFF::string2strand (const sstring& strand_str)
{
  Strand strand;
  if (strand_str.size())
    switch (strand_str[0])
      {
      case '+':
	strand = PlusStrand;
	break;
      case '-':
	strand = MinusStrand;
	break;
      case '.':
	strand = NoStrand;
	break;
      default:
	CLOGERR << "Warning: illegal strand character: '" << strand_str << "'\n";
	strand = NoStrand;
	break;
      }
  else
    strand = NoStrand;
  return strand;
}

GFF::Frame GFF::string2frame (const sstring& frame_str)
{
  Frame frame;
  if (frame_str == sstring("") || frame_str == sstring("."))
    frame = NoFrame;
  else
    {
      frame = (Frame) atoi (frame_str.c_str());
      if (frame < 0 || frame > 2)
	{
	  CLOGERR << "Warning: illegal frame string: '" << frame_str << "'\n";
	  frame = NoFrame;
	}
    }
  return frame;
}

void GFF::initialise (const sstring& s)
{
  vector<sstring> f = s.split ("\t", 0, 9);
  if (f.size() < 9) THROWEXPR ("Not a GFF string");

  seqname = f[0];
  source  = f[1];
  feature = f[2];
  start   = atoi (f[3].c_str());
  end     = atoi (f[4].c_str());
  score   = atof (f[5].c_str());
  strand  = string2strand (f[6]);
  frame   = string2frame (f[7]);
  group   = f[8];
}

Regexp GFF::key_value_regexp ("^([^=]+)=(.*)$");

const char* GFF::mask_tens_key = "mask";
const char* GFF::mask_units_key = "lmask";
const char* GFF::seq_key = "seq";

istream& operator>> (istream& in, GFF_list& gff_list)
{
  sstring s;
  while (in && !in.eof())
    {
      s.getline (in);
      if (GFF::regexp.Match (s.c_str()))
	{
	  GFF gff;
	  gff.initialise (s);
	  gff_list.push_back (gff);
	}
    }
  return in;
}

void GFF_list::load (const char* filename)
{
  ifstream infile (filename);
  if (!infile) THROWEXPR ("Couldn't open \"" << filename << "\" for reading");
  infile >> *this;
}
