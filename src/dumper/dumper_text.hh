/**
 * @file   dumper_text.hh
 *
 * @author Guillaume Anciaux <guillaume.anciaux@epfl.ch>
 *
 * @date   Tue Oct 29 22:09:05 2013
 *
 * @brief  This allows to generate a formated text file
 *
 * @section LICENSE
 *
 * Copyright INRIA and CEA
 *
 * The LibMultiScale is a C++ parallel framework for the multiscale
 * coupling methods dedicated to material simulations. This framework
 * provides an API which makes it possible to program coupled simulations
 * and integration of already existing codes.
 *
 * This Project was initiated in a collaboration between INRIA Futurs Bordeaux
 * within ScAlApplix team and CEA/DPTA Ile de France. 
 * The project is now continued at the Ecole Polytechnique Fédérale de Lausanne
 * within the LSMS/ENAC laboratory.
 *
 * This software is governed by the CeCILL-C license under French law and
 * abiding by the rules of distribution of free software.  You can  use, 
 * modify and/ or redistribute the software under the terms of the CeCILL-C
 * license as circulated by CEA, CNRS and INRIA at the following URL
 * "http://www.cecill.info". 
 *
 * As a counterpart to the access to the source code and  rights to copy,
 * modify and redistribute granted by the license, users are provided only
 * with a limited warranty  and the software's author,  the holder of the
 * economic rights,  and the successive licensors  have only  limited
 * liability. 
 *
 * In this respect, the user's attention is drawn to the risks associated
 * with loading,  using,  modifying and/or developing or reproducing the
 * software by the user in light of its specific status of free software,
 * that may mean  that it is complicated to manipulate,  and  that  also
 * therefore means  that it is reserved for developers  and  experienced
 * professionals having in-depth computer knowledge. Users are therefore
 * encouraged to load and test the software's suitability as regards their
 * requirements in conditions enabling the security of their systems and/or 
 * data to be ensured and,  more generally, to use and operate it in the 
 * same conditions as regards security. 
 *
 * The fact that you are presently reading this means that you have had
 * knowledge of the CeCILL-C license and that you accept its terms.
 *
 */

#ifndef __LIBMULTISCALE_DUMPER_TEXT_HH__
#define __LIBMULTISCALE_DUMPER_TEXT_HH__
/* -------------------------------------------------------------------------- */
#include "dumper.hh"
#include "compute_concat.hh"
#include <fstream>
/* -------------------------------------------------------------------------- */

__BEGIN_LIBMULTISCALE__

template <typename _Input>
class DumperText : public Dumper<_Input>{

  /* ------------------------------------------------------------------------ */
  /* Constructors/Destructors                                                 */
  /* ------------------------------------------------------------------------ */

public:

  DumperText(const std::string & name, ComponentLMInterface & d):
    Dumper<_Input>(name,d), compute_concat("",d){
    separator = "\t";
    precision = 5;
    is_head_printed = false;
    rank = 0;
    line_break = false;
    comment_tag = "#";
    no_print_entry_flag = false;
  };

  /* ------------------------------------------------------------------------ */
  /* Methods                                                                  */
  /* ------------------------------------------------------------------------ */

  void dump(_Input & cont);

  //! print the header of the text file (column names)
  template <typename Cont> void printHead(Cont & cont, std::ofstream & file);
  //! print one line of the text file
  template <typename Cont> void dumpCompute(Cont & cont, UInt entry, std::ofstream & file);

  void declareParams();



 protected:

  ComputeConcat<_Input> compute_concat;

  std::string separator;

  std::ofstream my_file;

  UInt is_head_printed;
  UInt precision;

  UInt rank;

  bool line_break;

  bool no_print_entry_flag;
  std::string comment_tag;
};

/* -------------------------------------------------------------------------- */
__END_LIBMULTISCALE__

#endif /* __LIBMULTISCALE_DUMPER_TEXT_HH__ */

