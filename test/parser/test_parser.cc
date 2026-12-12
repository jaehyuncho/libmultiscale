#define MAIN_SOURCE
/* -------------------------------------------------------------------------- */
#include <limits>
#include <iostream>
#include <fstream>
#include "lm_common.hh"
#include "algebraic_parser.hh"
/* -------------------------------------------------------------------------- */

int main(int argc, char ** argv){

  libmultiscale::AlgebraicExpressionParser p;
  
  std::string str;
  double result;
  std::ifstream file("command.config");
  while (std::getline(file, str))
    {
      bool r = p.parse(str, result);
      if (!r) {
	  std::cout << "-------------------------\n";
	  std::cout << "Parsing failed\n";
	  std::cout << "could not parse: \": " << str << "\"\n";
	  std::cout << "-------------------------\n";
      }
      else{
	std::cout << "-------------------------\n";
	std::cout << "Parsing succeeded\n";
	std::cout << "result = " << result << std::endl;
	std::cout << "-------------------------\n";
      }
    }
}
