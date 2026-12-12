/**
 * @file   domain_interface.hh
 *
 * @author Guillaume Anciaux <guillaume.anciaux@epfl.ch>
 *
 * @date   Mon Sep 08 23:40:22 2014
 *
 * @brief  This is the interface to all domain (model/plugins)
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

/* -------------------------------------------------------------------------- */
#ifndef DOMAIN_INTERFACE_H
#define DOMAIN_INTERFACE_H
/* -------------------------------------------------------------------------- */
#include "lm_parsable.hh"
#include "component_libmultiscale.hh"
/* -------------------------------------------------------------------------- */
__BEGIN_LIBMULTISCALE__
/* -------------------------------------------------------------------------- */
class FilterManager;
class ActionManager;
class Cube;
/* -------------------------------------------------------------------------- */

/**
 * Class DomainInterface
 * is the most generic interface to domains
 */

class DomainInterface : 
  public Parsable,
  public virtual ComponentLMInterface {

public:

  /* ------------------------------------------------------------------------ */
  /* Constructors/Destructors                                                 */
  /* ------------------------------------------------------------------------ */

  DomainInterface(DomainID id,CommGroup gid);
  DomainInterface(UInt Dim);
  DomainInterface();

  virtual ~DomainInterface();

  /* ------------------------------------------------------------------------ */
  /* Methods                                                                  */
  /* ------------------------------------------------------------------------ */

  //! initialization method
  virtual void init()=0; 

  //! generic access to potential energy
  virtual Real getEpot();
  //! virtual first step of a domain
  virtual void  performStep1();
  //! virtual second step of a domain
  virtual void  performStep2();
  //! virtual third step of a domain
  virtual void  performStep3();
  //! virtual fourth step of a domain
  virtual void  performStep4();
  //! virtual fifth step of a domain
  virtual void  performStep5();

  //! set internal timestep to a given value
  virtual void setTimeStep(Real ts)=0;
  //! set current timestep to a given value
  virtual void setCurrentStep(UInt ts)=0;
  //! get internal timestep to a given value
  virtual Real getTimeStep()=0;
  //! get current timestep to a given value
  virtual UInt getCurrentStep()=0;
  //! restart from xml file function
  virtual void readXMLFile(const std::string & filename)=0;

  /** the type of code used. Currently could be only of two kinds
      Atomic or Continu, for MD and continuum simulations */
  //! type of simulation
  UInt getType();
  /** return a group id referencing a subset of processor 
      where a domain is ran on */
  //! group of processor ID
  CommGroup getGroupID();
  //! domain ID
  DomainID getID();
  //! set the domain ID
  void setID(const DomainID & name);


  //! return the size of the domain ususefull to deal with pbc
  virtual void getDomainDimensions(Real * xmin,
				   Real * xmax)=0;
  //! return the size of the box associated to current processor
  virtual void getSubDomainDimensions(Real * xmin,
				      Real * xmax)=0;

  //! return the size of the domain ususefull to deal with pbc
  void getDomainDimensions(Cube & bbox);
  //! return the size of the box associated to current processor
  void getSubDomainDimensions(Cube & bbox);

  //! set the parameters common to all domains
  virtual void declareParams();

  //! add points for vector of reals
  virtual void addPoints(const std::vector<Real> & allPositions){LM_TOIMPLEMENT;};

  /* -------------------------------------------------------------------------- */
  //old material part
  /* ------------------------------------------------------------------------ */

  bool shouldRestart();
  //!function that return the restart file name
  const std::string & getRestartFile();
  

  /* -------------------------------------------------------------------------- */
  //functions for AMELCG
  /* ------------------------------------------------------------------------ */

  //! return product of force by descent direction (for AMELCG) */
  virtual Real getFdotDir()=0; 
  //! return max of forces (for AMELCG) 
  virtual Real getFMax()=0;
  //! return max of direction vector (for AMELCG) 
  virtual Real getDirMax()=0;
  //! return norm 2 of forces (for AMELCG)
  virtual Real getFNorm2()=0;
  //! return stuff for AMELCG
  virtual Real getFdotOldF()=0;
  //! update direction AMELCG
  virtual void updateDirection(Real beta)=0;
  //! return stuff for AMELCG
  virtual void saveForceVector()=0;
  //! displace in descent direction with given magnitude
  virtual void displaceTowardsDirection(Real alpha)=0;
  //! get amount of work done by external forces
  /* virtual double getExternalWork()=0; */
  /* //! set amount of work done by external forces */
  /* virtual void setExternalWork(double work)=0; */

  //! function to print the contain of the class
  virtual void printself(std::ostream & stream, int indent = 0) const;

  //! connect and build the adapted object
  virtual void connect(FilterManager & f);
  //! connect and build the adapted object
  virtual void connect(ActionManager & f);

  /* ------------------------------------------------------------------------ */
  /* Class Members                                                            */
  /* ------------------------------------------------------------------------ */
  
protected:

  //! type identifier
  UInt type; // type fe, md meshless, xfem

  /* -------------------------------------------------------------------------- */
  //old material part
  /* ------------------------------------------------------------------------ */
  
  //! restartfile name
  std::string restartfile;
  //! restart if exists flag
  bool restart_continue_if_notfound;

private:

  //! general id
  DomainID id;
  //! number for private group of communication
  CommGroup group_id; 
};
/* -------------------------------------------------------------------------- */

inline std::ostream& operator << (std::ostream& os,DomainInterface &obj){
  obj.printself(os);
  return os;
}
/* -------------------------------------------------------------------------- */

__END_LIBMULTISCALE__

#endif //DOMAIN_INTERFACE_H

