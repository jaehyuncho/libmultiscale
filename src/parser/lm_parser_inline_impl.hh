/**
 * @file   lm_parser_inline_impl.hh
 *
 * @author Guillaume Anciaux <guillaume.anciaux@epfl.ch>
 *
 * @date   Thu Jul 24 14:21:58 2014
 *
 * @brief  This is the central parser for LM
 *
 * @section LICENSE
 *
 * Copyright (©) 2010-2011 EPFL (Ecole Polytechnique Fédérale de Lausanne)
 * Laboratory (LSMS - Laboratoire de Simulation en Mécanique des Solides)
 *
 * LibMultiScale is free  software: you can redistribute it and/or  modify it under the
 * terms  of the  GNU Lesser  General Public  License as  published by  the Free
 * Software Foundation, either version 3 of the License, or (at your option) any
 * later version.
 *
 * LibMultiScale is  distributed in the  hope that it  will be useful, but  WITHOUT ANY
 * WARRANTY; without even the implied warranty of MERCHANTABILITY or FITNESS FOR
 * A  PARTICULAR PURPOSE. See  the GNU  Lesser General  Public License  for more
 * details.
 *
 * You should  have received  a copy  of the GNU  Lesser General  Public License
 * along with LibMultiScale. If not, see <http://www.gnu.org/licenses/>.
 *
 */

__BEGIN_LIBMULTISCALE__


/* -------------------------------------------------------------------------- */
template <typename T>
inline UInt Parser::parseNumber(T & d,std::stringstream & line){
  std::string buffer;
  UInt nb = strNext(buffer,line);
  Real res;
  bool alg_parsed = false;
  try {
    alg_parsed = math_parser.parse(buffer,res);
  }
  catch (std::string mess){
    LM_FATAL(getParserState() << std::endl
             << "\"" << line.str() << "\"" << std::endl
             << mess);
  }
  if (!alg_parsed){
    std::stringstream sbuf(buffer);
    sbuf >> res;
    if (sbuf.fail())
      LM_FATAL(getParserState() << std::endl
               << "\"" << line.str() << "\"" << std::endl
               << "could not parse "
               << line.str().substr(line.tellg()) << " or " << buffer);
  }
  d = static_cast<T>(res);
  return nb;
}

/* -------------------------------------------------------------------------- */
template <typename T>
inline UInt Parser::parseInteger(T & d,std::stringstream & line){
  return parseNumber<T>(d,line);
}
/* -------------------------------------------------------------------------- */
// inline void Parser::parseGeometry(GeomID & g,stringstream & line){
//   parseString(g,line);
//   __attribute__((unused)) Geometry * geom = GeometryManager::getManager().getGeometry(g);
//}

/* -------------------------------------------------------------------------- */
template <typename T>
inline UInt Parser::parse(T & val, std::stringstream & line){
  LM_TOIMPLEMENT;
}
/* -------------------------------------------------------------------------- */
template <typename T, UInt nb>
inline UInt Parser::parse(T (& val)[nb], std::stringstream & line){
  UInt n = 0;
  for (UInt i = 0; i < nb; ++i) {
    n += parse(val[i],line);
  }

  return n;
}
/* -------------------------------------------------------------------------- */

template <PhysicalQuantity q>
inline UInt Parser::parse(Quantity<q,1> & val, std::stringstream & line){
  Real tmp;
  UInt nb = parse(tmp,line);
  val = tmp*units_converter.getConversion<q>();
  return nb;
}
/* -------------------------------------------------------------------------- */
template <PhysicalQuantity q, UInt nbQ>
inline UInt Parser::parse(Quantity<q,nbQ> & val, std::stringstream & line){
  UInt nb_word = 0;
  for (UInt i = 0; i < nbQ; ++i) {
    Quantity<q> tmp;
    nb_word += parse(tmp,line);
    val[i] = tmp;
  }
  return nb_word;
}
/* -------------------------------------------------------------------------- */

template <>
inline UInt Parser::parse(std::string & val, std::stringstream & line){
  return strNext(val,line);
}
/* -------------------------------------------------------------------------- */
template <>
inline UInt Parser::parse(Real & val, std::stringstream & line){
  return parseNumber<Real>(val,line);
}
/* -------------------------------------------------------------------------- */

template <>
inline UInt Parser::parse(UInt & val, std::stringstream & line){
  return parseNumber<UInt>(val,line);
}
/* -------------------------------------------------------------------------- */


template <>
inline UInt Parser::parse<IntegrationSchemeMask>(IntegrationSchemeMask & mask,
                                                 std::stringstream & line){
  IntegrationSchemeMask value;
  std::string read_stage;
  UInt nb = Parser::strNext(read_stage,line);

  if (read_stage == "PRE_DUMP") value = PRE_DUMP;
  else if (read_stage == "PRE_STEP1") value |= PRE_STEP1;
  else if (read_stage == "PRE_STEP2") value |= PRE_STEP2;
  else if (read_stage == "PRE_STEP3") value |= PRE_STEP3;
  else if (read_stage == "PRE_STEP4") value |= PRE_STEP4;
  else if (read_stage == "PRE_STEP5") value |= PRE_STEP5;
  else if (read_stage == "PRE_STEP6") value |= PRE_STEP6;
  else if (read_stage == "PRE_STEP7") value |= PRE_STEP7;
  else if (read_stage == "PRE_FATAL") value |= PRE_FATAL;
  else {
    std::stringstream sstr;
    sstr << read_stage;
    nb += parseNumber(value,sstr);
  }

  mask |= value;

  return nb;
}

/* -------------------------------------------------------------------------- */


template <>
inline UInt Parser::parse(int & val, std::stringstream & line){
  return parseInteger(val,line);
}

template <>
inline UInt Parser::parse(char & val, std::stringstream & line) {
  std::string val_str;
  UInt nb = strNext(val_str, line);
  if (val_str.size() != 1) {
    LM_THROW("takes only one character");
  }
  val = val_str[0];
  return nb;
}
/* -------------------------------------------------------------------------- */

template <>
inline UInt Parser::parse(long & val, std::stringstream & line){
  return parseInteger(val,line);
}
/* -------------------------------------------------------------------------- */

template <>
inline UInt Parser::parse(bool & val, std::stringstream & line){
  return parseInteger(val,line);
}
/* -------------------------------------------------------------------------- */


template <>
inline UInt Parser::parse(FieldType & ftype,std::stringstream & line){
  std::string name;
  UInt nb = strNext(name,line);
  if (name == "position0")         ftype = _position0;
  else if (name == "position")     ftype = _position;
  else if (name == "displacement") ftype = _displacement;
  else if (name == "velocity")     ftype = _velocity;
  else if (name == "force")        ftype = _force;
  else if (name == "temperature")  ftype = _temperature;
  else if (name == "grouprank")    ftype = _grouprank;
  else if (name == "stress")       ftype = _stress;
  else if (name == "strain")       ftype = _strain;
  else if (name == "epot")         ftype = _epot;
  else LM_FATAL("unknown field type " << name);

  return nb;
}
/* -------------------------------------------------------------------------- */


template <>
inline UInt Parser::parse(Operator & op,std::stringstream & line){
  std::string name;
  UInt nb = strNext(name,line);
  if (name == "NONE"      ) op = OP_NONE      ;
  else if (name == "AVERAGE"   ) op = OP_AVERAGE   ;
  else if (name == "DENSITY"   ) op = OP_DENSITY   ;
  else if (name == "DEVIATION" ) op = OP_DEVIATION ;
  else if (name == "MAX"       ) op = OP_MAX       ;
  else if (name == "MIN"       ) op = OP_MIN       ;
  else if (name == "SUM"       ) op = OP_SUM       ;
  else LM_FATAL("unknown operator " << name);

  return nb;
}

/* -------------------------------------------------------------------------- */
template <>
inline UInt Parser::parse(LatticeType & ltype,std::stringstream & line){
  std::string name;
  UInt nb = strNext(name,line);
  if (name == "mono_atom_1d")      ltype = mono_atom_1d;
  else if (name == "hex_2d")       ltype = hex_2d;
  else if (name == "hex_2d_radial")ltype = hex_2d_radial;
  else if (name == "fcc_3d")       ltype = fcc_3d;
  else LM_FATAL("unknown lattice type " << name);

  return nb;
}
/* -------------------------------------------------------------------------- */
template <>
inline UInt Parser::parse(UnitSystem & usys,std::stringstream & line){
  std::string name;
  UInt nb = strNext(name,line);

       if (name == "RealUnits" ) usys = real_unit_system;      
  else if (name == "AtomsUnits") usys = atomic_unit_system;
  else if (name == "MetalUnits") usys = metal_unit_system;
  else LM_FATAL("unknown Units system " << name);

  return nb;
}
/* -------------------------------------------------------------------------- */

template <>
inline UInt Parser::parse(DOFType & dt,std::stringstream & line){
  std::string name;
  UInt nb = strNext(name,line);

  if      (name == "dt_local_master" ) dt = dt_local_master;     
  else if (name == "dt_local_slave")   dt = dt_local_slave;
  else if (name == "dt_local")         dt = dt_local; 
  else if (name == "dt_ghost")         dt = dt_ghost; 
  else if (name == "dt_all")           dt = dt_all;            
      
  else LM_FATAL("unknown DOFType " << name);

  return nb;
}
/* -------------------------------------------------------------------------- */

__END_LIBMULTISCALE__
