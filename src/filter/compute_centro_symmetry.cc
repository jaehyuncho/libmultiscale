/**
 * @file   compute_centro_symmetry.cc
 *
 * @author Guillaume Anciaux <guillaume.anciaux@epfl.ch>
 *
 * @date   Wed Jul 09 21:59:47 2014
 *
 * @brief  This computes the centro symmetry criterion over a set of points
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

/* -------------------------------------------------------------------------- */
#include "lm_common.hh"
#include "lib_md.hh"
#include "lib_dd.hh"
#include "lib_continuum.hh"
#include "compute_centro_symmetry.hh"
#include "trace_atom.hh"
#include "ref_point_data.hh"
/* -------------------------------------------------------------------------- */
#define SWAP(a,b)  {tmp = a; a = b; b = tmp;}
#define ISWAP(a,b) {itmp = a; a = b; b = itmp;}
/* -------------------------------------------------------------------------- */

__BEGIN_LIBMULTISCALE__


static void select(UInt k, UInt n, Real *arr)
{
  UInt i,ir,j,l,mid;
  Real a,tmp;

  arr--;
  l = 1;
  ir = n;
  for (;;) {
    if (ir <= l+1) {
      if (ir == l+1 && arr[ir] < arr[l]) {
        SWAP(arr[l],arr[ir]);
      }
      return;
    } else {
      mid=(l+ir) >> 1;
      SWAP(arr[mid],arr[l+1]);
      if (arr[l] > arr[ir]) {
        SWAP(arr[l],arr[ir]);
      }
      if (arr[l+1] > arr[ir]) {
        SWAP(arr[l+1],arr[ir]);
      }
      if (arr[l] > arr[l+1]) {
        SWAP(arr[l],arr[l+1]);
      }
      i = l+1;
      j = ir;
      a = arr[l+1];
      for (;;) {
        do i++; while (arr[i] < a);
        do j--; while (arr[j] > a);
        if (j < i) break;
        SWAP(arr[i],arr[j]);
      }
      arr[l+1] = arr[j];
      arr[j] = a;
      if (j >= k) ir = j-1;
      if (j <= k) l = i;
    }
  }
}

/* ---------------------------------------------------------------------- */

// function which sorts the array arr and move accordingly the iarr entries
//
static void select2(UInt k, UInt n, Real *arr, UInt *iarr)
{
  UInt i,ir,j,l,mid,ia,itmp;
  Real a,tmp;

  arr--;
  iarr--;
  l = 1;
  ir = n;
  for (;;) {
    if (ir <= l+1) {
      if (ir == l+1 && arr[ir] < arr[l]) {
        SWAP(arr[l],arr[ir]);
        ISWAP(iarr[l],iarr[ir]);
      }
      return;
    } else {
      mid=(l+ir) >> 1;
      SWAP(arr[mid],arr[l+1]);
      ISWAP(iarr[mid],iarr[l+1]);
      if (arr[l] > arr[ir]) {
        SWAP(arr[l],arr[ir]);
        ISWAP(iarr[l],iarr[ir]);
      }
      if (arr[l+1] > arr[ir]) {
        SWAP(arr[l+1],arr[ir]);
        ISWAP(iarr[l+1],iarr[ir]);
      }
      if (arr[l] > arr[l+1]) {
        SWAP(arr[l],arr[l+1]);
        ISWAP(iarr[l],iarr[l+1]);
      }
      i = l+1;
      j = ir;
      a = arr[l+1];
      ia = iarr[l+1];
      for (;;) {
        do i++; while (arr[i] < a);
        do j--; while (arr[j] > a);
        if (j < i) break;
        SWAP(arr[i],arr[j]);
        ISWAP(iarr[i],iarr[j]);
      }
      arr[l+1] = arr[j];
      arr[j] = a;
      iarr[l+1] = iarr[j];
      iarr[j] = ia;
      if (j >= k) ir = j-1;
      if (j <= k) l = i;
    }
  }
}

/* -------------------------------------------------------------------------- */

template <typename Cont>
template <bool pbc_x, bool pbc_y, bool pbc_z,UInt Dim, typename ContNeigh>
inline Real ComputeCentroSymmetry<Cont>::
computeCentroSymmetry(typename Cont::Ref & at,
		      Cont & cont,
		      Real * distsq,UInt * nearest,
		      UInt maxneigh,Real * pairs,
		      ContNeigh & neighbors){

  Real x[3] = {0,0,0};
  at.getPositions(x);

  UInt numneigh=0;

  Cube & bbox = cont.getBoundingBox();

  Real * d_size = bbox.getSize();
  Real * d_inv_size_half = bbox.getInvSizeHalf();

  typedef typename Cont::Ref Ref;
  typename ContNeigh::iterator it = neighbors.getIterator();
  Ref at_neighbor;
  UInt tested = 0;
  for (at_neighbor = it.getFirst(at); !it.end(); at_neighbor = it.getNext()) {

    Real x2[3] = {0,0,0};
    at_neighbor.getPositions(x2);

    if (x[0] == x2[0] &&
	x[1] == x2[1] &&
	x[2] == x2[2]) {
      continue;
    }

    Real d2 = at.template computeDistance<pbc_x,pbc_y,pbc_z>(x2, bbox);

  {
    CHECK_REF_TRACED(at){
      DUMP(" testing atom " << at_neighbor,DBG_MESSAGE);
      ++tested;
    }
  }


    if (d2 > rcut2) continue; //rejected

    DUMP(numneigh << "-th atom selected "
	 << (x[0] - x2[0])/3.614999975398666 << " "
	 << (x[1] - x2[1])/3.614999975398666 << " "
	 << (x[2] - x2[2])/3.614999975398666 << " "
	 << " d = " << sqrt(d2)/3.614999975398666
	 << " id = " << at_neighbor.getIndex(),DBG_DETAIL);
    distsq[numneigh] = d2;
    nearest[numneigh] = at_neighbor.getIndex();
    ++numneigh;
  }

  // if not 12 neighbors, centro = 0.0
  if (numneigh < 12) return 0.0;
  LM_ASSERT(numneigh <= maxneigh,
   	    "oooooooo pas bon ca " << numneigh << " !< " << maxneigh);
  DUMP("found " << numneigh << " atoms as first neighbors !", DBG_DETAIL);
  // store 12 nearest neighs in 1st 12 locations of distsq and nearest
  select2(12,numneigh,distsq,nearest);

  {
    CHECK_REF_TRACED(at){
      DUMP("CONCERNING atom " << at,DBG_MESSAGE);
      DUMP(" I found " << numneigh << "/" << tested << " closest neighbors",DBG_MESSAGE);
      for (UInt j = 0; j < numneigh; j++) {
	UInt jj = nearest[j];
	typename Cont::Ref atjj = cont.get(jj);
	DUMP("d = " << distsq[j] << " " << atjj,DBG_MESSAGE);
      }
      DUMP("endlist",DBG_MESSAGE);
      DUMP("my bbox is " << bbox,DBG_MESSAGE);
    }
  }

  // R = Ri + Rj for each of 66 i,j pairs among 12 neighbors
  // pairs = squared length of each R

  DUMP("looping over neighbors of atom : " << at,DBG_DETAIL);

  typename Cont::Ref atjj;
  typename Cont::Ref atkk;

  UInt n = 0;
  UInt j,jj,k,kk;
  for (j = 0; j < 12; j++) {
    jj = nearest[j];
    atjj = cont.get(jj);

    Real x2[3];
    atjj.getPositions(x2);

    for (k = j+1; k < 12; k++) {
      kk = nearest[k];
      atkk = cont.get(kk);

      pairs[n] = 0.0;

      for (UInt i = 0; i < Dim; ++i) {
	Real del1 = atjj.position(i) - x[i];
	if ((pbc_x && i == 0) || (pbc_y && i == 1) || (pbc_z && i == 2)){
	  int offset = static_cast<int>(del1*d_inv_size_half[i]);
	  del1 -= offset*d_size[i];
	}
	Real del2 = atkk.position(i) - x[i];
	if ((pbc_x && i == 0) || (pbc_y && i == 1) || (pbc_z && i == 2)){
	  int offset = static_cast<int>(del2*d_inv_size_half[i]);
	  del2 -= offset*d_size[i];
	}
	Real del = del1 + del2;
	pairs[n] += del*del;
      }
      ++n;
    }
  }
  // store 6 smallest pair distances in 1st 6 locations of pairs
  select(6,66,pairs);
  // centrosymmetry = sum of 6 smallest squared values
  Real value = 0.0;
  for (j = 0; j < 6; j++) {
    DUMP("value(" << value << ")+= " << pairs[j],DBG_DETAIL);

    {
      CHECK_REF_TRACED(at){
	DUMP("add " << pairs[j] << " to " << value << " giving " <<
	     value + pairs[j],DBG_MESSAGE);
	}
    }

    value += pairs[j];

  }

  DUMP("centrosymmetry computed for atom "
       << x[0] << " " << x[1] << " " << x[2] << " : " << value,DBG_DETAIL);
  return value;
}
/* -------------------------------------------------------------------------- */

template <typename Cont>
template <bool pbc_x, bool pbc_y, bool pbc_z,UInt Dim, typename ContNeigh>
inline void ComputeCentroSymmetry<Cont>::computePerAtomCentroSymmetry(Cont & cont, ContNeigh & contNeigh){
  UInt index = 0;
  UInt maxneigh = 300;
  Real * distsq = new Real[maxneigh];
  UInt * nearest = new UInt[maxneigh];
  Real pairs[66];

  typename Cont::iterator it = cont.getIterator();

  for (typename Cont::Ref at = it.getFirst(); !it.end(); at = it.getNext(),++index){

    if (index %100000 == 0)
      DUMP("computing centrosymmetry for atom " << index << "/" << cont.nbElem(),DBG_INFO);

    Real value = computeCentroSymmetry<pbc_x,pbc_y,pbc_z,Dim>(at,cont,distsq,nearest,maxneigh,
							      pairs,contNeigh);

    this->add(value);
  }
}

/* -------------------------------------------------------------------------- */

template <typename Cont>
template <UInt Dim, typename ContNeigh>
inline void ComputeCentroSymmetry<Cont>::computePerAtomCentroSymmetry(Cont & cont, ContNeigh & contNeigh){

  UInt pbc[3] = {0,0,0};
  for (UInt i = 0; i < Dim; ++i) pbc[i] = pbc_flag[i];

  if (pbc[0] == 0 && pbc[1] == 0 && pbc[2] == 0)
    computePerAtomCentroSymmetry<false,false,false,Dim>(cont,contNeigh);

  if (pbc[0] == 1 && pbc[1] == 0 && pbc[2] == 0)
    computePerAtomCentroSymmetry<true,false,false,Dim>(cont,contNeigh);

  if (pbc[0] == 1 && pbc[1] == 1 && pbc[2] == 0)
    computePerAtomCentroSymmetry<true,true,false,Dim>(cont,contNeigh);

  if (pbc[0] == 1 && pbc[1] == 1 && pbc[2] == 1)
    computePerAtomCentroSymmetry<true,true,true,Dim>(cont,contNeigh);

  if (pbc[0] == 1 && pbc[1] == 0 && pbc[2] == 1)
    computePerAtomCentroSymmetry<true,false,true,Dim>(cont,contNeigh);

  if (pbc[0] == 0 && pbc[1] == 1 && pbc[2] == 0)
    computePerAtomCentroSymmetry<false,true,false,Dim>(cont,contNeigh);

  if (pbc[0] == 0 && pbc[1] == 1 && pbc[2] == 1)
    computePerAtomCentroSymmetry<false,true,true,Dim>(cont,contNeigh);

  if (pbc[0] == 0 && pbc[1] == 0 && pbc[2] == 1)
    computePerAtomCentroSymmetry<false,false,true,Dim>(cont,contNeigh);

}


/* -------------------------------------------------------------------------- */

template <typename Cont>
void ComputeCentroSymmetry<Cont>::build(Cont & cont){

  static const UInt Dim = Cont::Dim;
  LM_ASSERT(Dim == 3,"cannot work if not in 3D!");

  rcut2 = rcut*rcut;

  Cube cube = cont.getBoundingBox();
  DUMP("compute centro BBOX " << cube,DBG_INFO);


  for (UInt i = 0; i < Dim; ++i) {
    cube.setXmin(i, cube.getXmin()[i] - this->skin[i]);
    cube.setXmax(i, cube.getXmax()[i] + this->skin[i]);
  }



  this->empty();

  typedef ContainerNeighborAtoms<typename Cont::Ref,Dim> ContNeigh;
  ContNeigh neighbors(cube,rcut);
  neighbors.fillGrid(cont);
  //  neighbors.setPBCFlag(pbc_flag);

#ifdef TRACE_ATOM
  UInt indexes[3];
  neighbors.coordinates2CartesianIndex(trace_ref,indexes);
  DUMP("box indexes containing the traced atom "
       << indexes[0] << " "
       << indexes[1] << " "
       << indexes[2],DBG_MESSAGE);

  UInt index;
  neighbors.coordinates2Index(trace_ref,index);
  DUMP("box index containing the traced atom "
       << indexes,DBG_MESSAGE);

  DUMP("block outside contains " << neighbors.getBlockOutside().size(),DBG_MESSAGE)
#endif



  this->computePerAtomCentroSymmetry<Dim>(cont,neighbors);

  this->name_computed.clear();
  this->name_computed.push_back("centro_symmetry");
}

/* -------------------------------------------------------------------------- */
/* LMDESC CENTRO
   This computes the centrosymmetry for a set of points
   centro-symmetry criterion is detailed in
   Kelchner, C. L., Plimpton, S. J., Hamilton, J. C., Nov 1998. Dislocation
   nucleation and defect structure during surface indentation. Phys. Rev. B
   58 (17), 11085-11088.
*/

/* LMEXAMPLE
   COMPUTE centro CENTRO INPUT md RCUT 3.7
 */

template <typename _Input>
inline void ComputeCentroSymmetry<_Input>::declareParams(){

  /* LMKEYWORD RCUT
     Specify the cutoff radius to be used for the neighbor detection
  */
  this->parseKeyword("RCUT", rcut);
  /* LMKEYWORD PBC
     Specify the pbc flags (one per direction) for neighbor detection
  */
  this->parseVectorKeyword("PBC",spatial_dimension,pbc_flag, VEC_DEFAULTS(false, false, false));

  /* LMKEYWORD SKIN
     Specify the additional tolerance to be given per spatial direction to
     ensure a large enough search grid
  */
  this->parseVectorKeyword("SKIN", spatial_dimension, skin, VEC_DEFAULTS(0., 0., 0.));
};

/* -------------------------------------------------------------------------- */

DECLARE_COMPUTE_REF(ComputeCentroSymmetry,LIST_ATOM_MODEL);
DECLARE_COMPUTE_REF(ComputeCentroSymmetry,LIST_CONTINUUM_MODEL);
DECLARE_COMPUTE_REF(ComputeCentroSymmetry,LIST_DD_MODEL);
DECLARE_COMPUTE_REFPOINT(ComputeCentroSymmetry);
DECLARE_COMPUTE_GENERIC_MESH(ComputeCentroSymmetry);

__END_LIBMULTISCALE__
