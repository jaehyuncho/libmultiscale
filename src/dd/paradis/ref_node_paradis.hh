/**
 * @file   ref_node_paradis.hh
 *
 * @author Guillaume Anciaux <guillaume.anciaux@epfl.ch>
 * @author Max Hodapp <max.hodapp@epfl.ch>
 * @author Jaehyun Cho <jaehyun.cho@epfl.ch>
 *
 * @date   Mon Oct 28 19:23:14 2013
 *
 * @brief  Nodal reference of ParaDiS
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

#ifndef __LIBMULTISCALE_REF_NODE_PARADIS_HH__
#define __LIBMULTISCALE_REF_NODE_PARADIS_HH__
/* -------------------------------------------------------------------------- */
//ParaDis includes
#define PARALLEL
#include <mpi.h>
extern "C"{
#include "Typedefs.h"
#include "Home.h"
}
#undef PARALLEL
/* -------------------------------------------------------------------------- */
#include "ref_node_dd.hh"
/* -------------------------------------------------------------------------- */

__BEGIN_LIBMULTISCALE__

/* -------------------------------------------------------------------------- */
class DomainPARADIS;
class ComparatorRefPARADISNode;
/* -------------------------------------------------------------------------- */

/**
 * Class RefPARADISNode
 *
 */

class RefPARADISNode : public RefDDNode<3>
{

  /* ------------------------------------------------------------------------ */
  /* Typedefs                                                                 */
  /* ------------------------------------------------------------------------ */  
  
public:

  //! generic container of the original model container
  typedef DomainPARADIS Domain;
  //! node comparator class to be usable in maps
  typedef ComparatorRefPARADISNode RefComparator;

  static const UInt Dim = 3; 

  /* ------------------------------------------------------------------------ */
  /* Constructors/Destructors                                                 */
  /* ------------------------------------------------------------------------ */
  
 public:

  RefPARADISNode()
    :fakestress(0)
  {}
  
  RefPARADISNode(int index)
    :fakestress(0)
    {
      index_node = index;
    }

  /* ------------------------------------------------------------------------ */
  /* Methods                                                                  */
  /* ------------------------------------------------------------------------ */
  
  bool operator == (RefPARADISNode & ref){
    return (ref.index_node == index_node);
  };

  double & position0(unsigned int i){
    return position(i);
  }


  double & position(unsigned int i){
    switch (i){
      case 0 :
        return paradis_ptr->nodeKeys[this->index_node]->x;
        break;
      case 1 :
        return paradis_ptr->nodeKeys[this->index_node]->y;
        break;
      case 2 :
        return paradis_ptr->nodeKeys[this->index_node]->z;
        break;
    }
    double * p = NULL;
    return *p;
  }
  

  double & prev_position(unsigned int i){
    switch (i){
      case 0 :
        return paradis_ptr->nodeKeys[this->index_node]->oldx;
        break;
      case 1 :
        return paradis_ptr->nodeKeys[this->index_node]->oldy;
        break;
      case 2 :
        return paradis_ptr->nodeKeys[this->index_node]->oldz;
        break;
    }
    double * p = NULL;
    return *p;
  }
  
  double & velocity(unsigned int i){
    switch (i){
      case 0 :
        return paradis_ptr->nodeKeys[this->index_node]->vX;
        break;
      case 1 :
        return paradis_ptr->nodeKeys[this->index_node]->vY;
        break;
      case 2 :
        return paradis_ptr->nodeKeys[this->index_node]->vZ;
        break;
      }
    double * p = NULL;
    return *p;
  }

  double & burgersVectorX(unsigned int n){
    return paradis_ptr->nodeKeys[this->index_node]->burgX[n];
  }

  double & burgersVectorY(unsigned int n){
    return paradis_ptr->nodeKeys[this->index_node]->burgY[n];
  }

  double & burgersVectorZ(unsigned int n){
    return paradis_ptr->nodeKeys[this->index_node]->burgZ[n];
  }

  double & normalVectorX(unsigned int n){
    return paradis_ptr->nodeKeys[this->index_node]->nx[n];
  }

  double & normalVectorY(unsigned int n){
    return paradis_ptr->nodeKeys[this->index_node]->ny[n];
  }

  double & normalVectorZ(unsigned int n){
    return paradis_ptr->nodeKeys[this->index_node]->nz[n];
  }

  int & numNbrsIndexNode(unsigned int idx){
    return paradis_ptr->nodeKeys[idx]->numNbrs;
  }

  double & getNeighborNodeCoord(unsigned int n, unsigned int i){
    
    UInt my_domain = paradis_ptr->myDomain;
    Node_t current = *paradis_ptr->nodeKeys[this->index_node];
    
    Tag_t *tag = current.nbrTag;
    UInt tag_domain = tag[n].domainID;
    int idx_for_neighbor = tag[n].index;
    
    if(my_domain == tag_domain){
      switch (i){
      case 0 :
    	return paradis_ptr->nodeKeys[idx_for_neighbor]->x;
    	break;
      case 1 :
    	return paradis_ptr->nodeKeys[idx_for_neighbor]->y;
    	break;
      case 2 :
    	return paradis_ptr->nodeKeys[idx_for_neighbor]->z;
    	break;
      }
    }else{
      switch (i){
      case 0 :
    	return paradis_ptr->remoteDomainKeys[tag_domain]->nodeKeys[idx_for_neighbor]->x;
    	break;
      case 1 :
    	return paradis_ptr->remoteDomainKeys[tag_domain]->nodeKeys[idx_for_neighbor]->y;
    	break;
      case 2 :
    	return paradis_ptr->remoteDomainKeys[tag_domain]->nodeKeys[idx_for_neighbor]->z;
    	break;
      }      
    }
    double * p = NULL;
    return *p;
  }

  // Component i (0,1,2 = x,y,z) of the glide-plane normal of this node's arm n.
  // (The normal of a segment is stored on both of its nodes; read it from this node.
  //  Earlier versions read nx[i]/ny[i]/nz[i] of the neighbour node, i.e. mixed the
  //  component index with an arm index: wrong, and out of bounds for 1-arm neighbours.)
  double & getNormal(unsigned int n, unsigned int i){
    Node_t * node = paradis_ptr->nodeKeys[this->index_node];
    switch (i){
    case 0 : return node->nx[n];
    case 1 : return node->ny[n];
    default: return node->nz[n];
    }
  }

 
  int & getNeighborNodeIndex0(unsigned int n){
    Node_t current = *paradis_ptr->nodeKeys[this->index_node];
    Tag_t *tag = current.nbrTag;
    return tag[n].index0;
  }
  
  int & getNeighborNodeIndex(unsigned int n){
    Node_t current = *paradis_ptr->nodeKeys[this->index_node];
    Tag_t *tag = current.nbrTag;
    return tag[n].index;
  }  

  // int & isNeighborNodeSlave(unsigned int n){
  //   UInt my_domain = paradis_ptr->myDomain;
  //   Node_t current = *paradis_ptr->nodeKeys[this->index_node];
    
  //   Tag_t *tag = current.nbrTag;
  //   UInt tag_domain = tag[n].domainID;
  //   int idx_for_neighbor = tag[n].index;
    
  //   // if(my_domain == tag_domain)
  //   //   return paradis_ptr->nodeKeys[idx_for_neighbor]->constraint == 100;
  //   // else
  //   //   return paradis_ptr->remoteDomainKeys[tag_domain]->nodeKeys[idx_for_neighbor]->constraint == 100;
    
  //   if(my_domain == tag_domain){
  //     if(paradis_ptr->nodeKeys[idx_for_neighbor]->constraint == 100) return 1;
  //     else return 0;
  //   } else {
  //     if(paradis_ptr->remoteDomainKeys[tag_domain]->nodeKeys[idx_for_neighbor]->constraint == 100) return 1;
  //     else return 0;
  //   }
    
  // }

  int & getNbrNeighborsOfNeighbor(unsigned int n){
    UInt my_domain = paradis_ptr->myDomain;
    Node_t current = *paradis_ptr->nodeKeys[this->index_node];
    
    Tag_t *tag = current.nbrTag;
    UInt tag_domain = tag[n].domainID;
    int idx_for_neighbor = tag[n].index;
    if(my_domain == tag_domain)
      return paradis_ptr->nodeKeys[idx_for_neighbor]->numNbrs;
    else
      return paradis_ptr->remoteDomainKeys[tag_domain]->nodeKeys[idx_for_neighbor]->numNbrs;
  }



  int &  getIndex0(){
    return paradis_ptr->nodeKeys[this->index_node]->myTag.index0;
  }
  
  int &  getIndex(){
    return paradis_ptr->nodeKeys[this->index_node]->myTag.index;
  }  

  double & force(unsigned int i){
    switch (i){
      case 0 :
        return paradis_ptr->nodeKeys[this->index_node]->fX;
        break;
      case 1 :
        return paradis_ptr->nodeKeys[this->index_node]->fY;
        break;
      case 2 :
        return paradis_ptr->nodeKeys[this->index_node]->fZ;
        break;
      }
    double * p = NULL;
    return *p;
  }
  double & stress(unsigned int i){//PROBLEM!!! ParaDiS only stores projected stresses \sigma \cdot b. ?????WHAT TO DO?
    return fakestress;//nodal_stress->at(index_node,i);
  }
  void getIndexes(int & n){
    n = index_node;
  }

  void setIndex(UInt index){
    index_node = index;
  }

  void setHome(Home_t * paradis_ptr){this->paradis_ptr = paradis_ptr;};

  // Get the number of neighbors
  UInt getNbrOfNeighs()     { return UInt(this->paradis_ptr->nodeKeys[this->index_node]->numNbrs); }
  
  void setSlave(){
    set_slave(this->paradis_ptr->nodeKeys[this->index_node]);
  }
  void releaseSlave(){
    release_slave(this->paradis_ptr->nodeKeys[this->index_node]);
  }
  bool isSlave(){
    if(is_slave(this->paradis_ptr->nodeKeys[this->index_node])==1)
      return true;
    else
      return false;
  }
  
  // Set the glide-plane normal of this node's arm n to nrm (unit vector), on both nodes of
  // the segment: this node's arm and the neighbour's arm that points back here. Returns
  // false (nothing changed) when the neighbour lives on another domain, whose copy could
  // not be updated consistently from here.
  bool setArmNormal(unsigned int n, const double nrm[3]){
    Node_t * node = paradis_ptr->nodeKeys[this->index_node];
    if ((int)n >= node->numNbrs) return false;
    Tag_t & tag = node->nbrTag[n];
    if (tag.domainID != paradis_ptr->myDomain) return false;
    Node_t * nbr = paradis_ptr->nodeKeys[tag.index];
    if (nbr == NULL) return false;
    int back = -1;
    for (int a = 0; a < nbr->numNbrs; ++a)
      if (nbr->nbrTag[a].domainID == node->myTag.domainID &&
	  nbr->nbrTag[a].index == node->myTag.index) { back = a; break; }
    if (back < 0) return false;
    node->nx[n] = nrm[0]; node->ny[n] = nrm[1]; node->nz[n] = nrm[2];
    nbr->nx[back] = nrm[0]; nbr->ny[back] = nrm[1]; nbr->nz[back] = nrm[2];
    return true;
  }

  int getConstraint(){return this->paradis_ptr->nodeKeys[this->index_node]->constraint;}

  void setOldVel(unsigned int i, Real oldv){
    switch (i){
      case 0 :
	paradis_ptr->nodeKeys[this->index_node]->oldvX = oldv;
	return;
      case 1 :
	paradis_ptr->nodeKeys[this->index_node]->oldvY = oldv;
	return;
      case 2 :
	paradis_ptr->nodeKeys[this->index_node]->oldvZ = oldv;
	return;
    }    
    return;
  }

  void release(UInt nbr_index){
    // paradis_ptr->nodeKeys[this->index_node]->constraint = 0;

    // UInt index_for_neighbor = paradis_ptr->nodeKeys[this->index_node]->nbrTag[0].index;
    // paradis_ptr->nodeKeys[this->index_node]->oldvX = 
    //   0.5*(paradis_ptr->nodeKeys[index_for_neighbor]->oldvX + 
    // 	   paradis_ptr->nodeKeys[nbr_index]->oldvX); 
    // paradis_ptr->nodeKeys[this->index_node]->oldvY = 
    //   0.5*(paradis_ptr->nodeKeys[index_for_neighbor]->oldvY + 
    // 	   paradis_ptr->nodeKeys[nbr_index]->oldvY);
    // paradis_ptr->nodeKeys[this->index_node]->oldvZ = 
    //   0.5*(paradis_ptr->nodeKeys[index_for_neighbor]->oldvZ + 
    // 	   paradis_ptr->nodeKeys[nbr_index]->oldvZ); 

    // InsertArm( paradis_ptr,
    // 	       paradis_ptr->nodeKeys[this->index_node],
    // 	       &paradis_ptr->nodeKeys[nbr_index]->myTag,
    // 	       -1.0*(paradis_ptr->nodeKeys[this->index_node]->burgX[0]),
    // 	       -1.0*(paradis_ptr->nodeKeys[this->index_node]->burgY[0]),
    // 	       -1.0*(paradis_ptr->nodeKeys[this->index_node]->burgZ[0]),
    // 	       paradis_ptr->nodeKeys[this->index_node]->nx[0],
    // 	       paradis_ptr->nodeKeys[this->index_node]->ny[0],
    // 	       paradis_ptr->nodeKeys[this->index_node]->nz[0],0,1);
    // paradis_ptr->nodeKeys[this->index_node]->numNbrs = 2;
  }

  /* -----------------------------------------------------------------  
  This function adds new arm pointing a new node (nbr_x, nbr_y, nbr_z) in
  the given (pinned) node having single arm. 
  Finally,the given node has two arms.
  -------------------------------------------------------------------*/
  void insert_MD_coord_as_neighbor(Real nbr_x, Real nbr_y, Real nbr_z){
    Node_t current = *paradis_ptr->nodeKeys[this->index_node];

    //create new node //
    Node_t *newNode = GetNewNativeNode(paradis_ptr);
    FreeNodeArms(newNode);
    //    AllocNodeArms(newNode,0);
    newNode->native = 1;
    // newNode->slave = 1;
    set_slave(newNode);
    // newNode->constraint = 7;
    newNode->x = nbr_x;
    newNode->y = nbr_y;
    newNode->z = nbr_z;

    // connect from the given node to the new node
    InsertArm( paradis_ptr,
	       paradis_ptr->nodeKeys[this->index_node],
	       &newNode->myTag,
	       -1.0*(current.burgX[0]),-1.0*(current.burgY[0]),-1.0*(current.burgZ[0]),
	       current.nx[0], current.ny[0], current.nz[0],0,1);

    // connect from the new node to the given node
    InsertArm( paradis_ptr,
	       newNode,
	       &paradis_ptr->nodeKeys[this->index_node]->myTag,
	       current.burgX[0],current.burgY[0],current.burgZ[0],
	       current.nx[0], current.ny[0], current.nz[0],0,1);    
  }
  
  // int getNeighConstraint(UInt i){
  //   Node_t * current = paradis_ptr->nodeKeys[this->index_node];
  //   Node_t * neighbor = GetNeighborNode(paradis_ptr,current,i);
  //   return neighbor->constraint;
  // }
  
  /* -----------------------------------------------------------------  
  This function removes the given node, and 
  change two neighboring nodes as pinned nodes having a single arm
  -------------------------------------------------------------------*/
  void delete_node(){


    Node_t * current = paradis_ptr->nodeKeys[this->index_node];
    UInt  NBneighbors = current->numNbrs;
    if(NBneighbors != 2)
      LM_FATAL("delete node supports only node having two neighbors "); 

    for (UInt i=0; i<NBneighbors; ++i){
      Node_t * neighbor = GetNeighborNode(paradis_ptr,current,i);
      UInt NBneighbors_neighbor = neighbor->numNbrs;

      Tag_t t0_tag;
      Real t0_burgX;Real t0_burgY;Real t0_burgZ;
      Real t0_armfx;Real t0_armfy;Real t0_armfz;
      Real t0_nx;Real t0_ny;Real t0_nz;
      Real t0_sigbLoc;Real t0_sigbRem;
      
      bool assigned (false);

      Tag_t t1_tag = current->nbrTag[(i+1)%2];
      Real t1_burgX = current->burgX[(i+1)%2];
      Real t1_burgY = current->burgY[(i+1)%2];
      Real t1_burgZ = current->burgZ[(i+1)%2];
      Real t1_armfx = current->armfx[(i+1)%2];
      Real t1_armfy = current->armfy[(i+1)%2];
      Real t1_armfz = current->armfz[(i+1)%2];
      Real t1_nx = current->nx[(i+1)%2];
      Real t1_ny = current->ny[(i+1)%2];
      Real t1_nz = current->nz[(i+1)%2];
      Real t1_sigbLoc = current->sigbLoc[(i+1)%2];
      Real t1_sigbRem = current->sigbRem[(i+1)%2];
      
      for (UInt j=0; j<NBneighbors_neighbor; ++j){
	UInt index_for_neighbor_of_neighbor = neighbor->nbrTag[j].index;
	if(index_for_neighbor_of_neighbor!=this->index_node){
	  t0_tag = neighbor->nbrTag[j];
	  t0_burgX = neighbor->burgX[j];
	  t0_burgY = neighbor->burgY[j];
	  t0_burgZ = neighbor->burgZ[j];
	  t0_armfx = neighbor->armfx[j];
	  t0_armfy = neighbor->armfy[j];
	  t0_armfz = neighbor->armfz[j];
	  t0_nx = neighbor->nx[j];
	  t0_ny = neighbor->ny[j];
	  t0_nz = neighbor->nz[j];
	  t0_sigbLoc = neighbor->sigbLoc[j];
	  t0_sigbRem = neighbor->sigbRem[j];
	  assigned = true;
	} 
      }
      if(!assigned)
	LM_FATAL("not assigned"); 
      
      FreeNodeArms(neighbor);
      AllocNodeArms(neighbor,2);

      neighbor->nbrTag[0] = t0_tag;
      neighbor->burgX[0] = t0_burgX;
      neighbor->burgY[0] = t0_burgY;
      neighbor->burgZ[0] = t0_burgZ;
      neighbor->armfx[0] = t0_armfx;
      neighbor->armfy[0] = t0_armfy;
      neighbor->armfz[0] = t0_armfz;
      neighbor->nx[0] = t0_nx;
      neighbor->ny[0] = t0_ny;
      neighbor->nz[0] = t0_nz;
      neighbor->sigbLoc[0] = t0_sigbLoc;
      neighbor->sigbRem[0] = t0_sigbRem;

      neighbor->nbrTag[1] = t1_tag;
      neighbor->burgX[1] = t1_burgX;
      neighbor->burgY[1] = t1_burgY;
      neighbor->burgZ[1] = t1_burgZ;
      neighbor->armfx[1] = t1_armfx;
      neighbor->armfy[1] = t1_armfy;
      neighbor->armfz[1] = t1_armfz;
      neighbor->nx[1] = t1_nx;
      neighbor->ny[1] = t1_ny;
      neighbor->nz[1] = t1_nz;
      neighbor->sigbLoc[1] = t1_sigbLoc;
      neighbor->sigbRem[1] = t1_sigbRem;
      
    }
    // delete current node and its arms
    FreeNodeArms(current);
    FreeNode(paradis_ptr,this->index_node);
  }

  // void slaving(){
  //   paradis_ptr->nodeKeys[this->index_node]->constraint = 100;
  // }
  // void unslaving(){
  //   paradis_ptr->nodeKeys[this->index_node]->slave = 0;
  // }

  // void constrain(){
  //   paradis_ptr->nodeKeys[this->index_node]->constraint = 7;
  // }
  // void unconstrain(){
  //   paradis_ptr->nodeKeys[this->index_node]->constraint = 0;
  // }
  
  /* ------------------------------------------------------------------------ */
  /* Class Members                                                            */
  /* ------------------------------------------------------------------------ */
  
  friend class ContainerPARADISNode;

private:
  
  Home_t * paradis_ptr;
  unsigned int index_node;
  unsigned int index0_node;  
  double fakestress;//This is a temprary fix to make the dumpers work: FIXMETILL

};
/* -------------------------------------------------------------------------- */

class ComparatorRefPARADISNode{
 public:

  bool operator()(RefPARADISNode & r1,RefPARADISNode & r2) const{
    //    return r1.index_atome < r2.index_atome;
    LM_TOIMPLEMENT;
  }

  bool operator()(const RefPARADISNode & r1,const RefPARADISNode & r2) const{
    LM_TOIMPLEMENT;
  }
};

/* -------------------------------------------------------------------------- */


inline std::ostream& operator << (std::ostream& os,RefPARADISNode &ref){
  int n;
  ref.getIndexes(n);

  os << "PARADISNode reference : " << n;
  return os;
}
/* -------------------------------------------------------------------------- */

__END_LIBMULTISCALE__


#endif /* __LIBMULTISCALE_REF_NODE_PARADIS_HH__ */
