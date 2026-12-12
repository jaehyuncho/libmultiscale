#===============================================================================
# @file   thermal_coupling.cmake
#
# @author Guillaume Anciaux <guillaume.anciaux@epfl.ch>
# @author Srinivasa Babu Ramisetti <srinivasa.ramisetti@epfl.ch>
#
# @date   Thu Sep 18 10:34:22 2014
#
# @brief  Thermal coupling package
#
# @section LICENSE
#
# Copyright (©) 2010-2011 EPFL (Ecole Polytechnique Fédérale de Lausanne)
# Laboratory (LSMS - Laboratoire de Simulation en Mécanique des Solides)
#
# LibMultiScale is free  software: you can redistribute it and/or  modify it under the
# terms  of the  GNU Lesser  General Public  License as  published by  the Free
# Software Foundation, either version 3 of the License, or (at your option) any
# later version.
#
# LibMultiScale is  distributed in the  hope that it  will be useful, but  WITHOUT ANY
# WARRANTY; without even the implied warranty of MERCHANTABILITY or FITNESS FOR
# A  PARTICULAR PURPOSE. See  the GNU  Lesser General  Public License  for more
# details.
#
# You should  have received  a copy  of the GNU  Lesser General  Public License
# along with LibMultiScale. If not, see <http://www.gnu.org/licenses/>.
#
#===============================================================================

package_declare(THERMALCOUPLING
  DESCRIPTION "THERMAL_COUPLING features"
  DEFAULT OFF
  )

#if(LIBMULTISCALE_THERMAL_COUPLING)
#  list(APPEND LIBMULTISCALE_DEFINITIONS LIBMULTISCALE_USE_THERMAL_COUPLING)
#endif()

set(LIBMULTISCALE_COUPLER_HDRS_LIST_THERMAL_COUPLING
  coupling/thermal_filter_restitution.hh  
  )

set(LIBMULTISCALE_FILTER_HDRS_LIST_THERMAL_COUPLING
  filter/compute_spatial_filter.hh
  filter/compute_fmm.hh
  filter/compute_thermal_energy.hh
  )

set(LIBMULTISCALE_STIMULATION_HDRS_LIST_THERMAL_COUPLING
  stimulation/stimulation_generalizedlangevin.hh
  stimulation/stimulation_thermostat_filtering.hh
  )

set(LIBMULTISCALE_THERMAL_COUPLING_FILES
  ${LIBMULTISCALE_COUPLER_HDRS_LIST_THERMAL_COUPLING}
  ${LIBMULTISCALE_FILTER_HDRS_LIST_THERMAL_COUPLING}
  ${LIBMULTISCALE_STIMULATION_HDRS_LIST_THERMAL_COUPLING}
  coupling/thermal_filter_restitution.cc
  filter/compute_fmm.cc
  filter/compute_spatial_filter.cc
  filter/compute_thermal_energy.cc
  stimulation/stimulation_thermostat_filtering.cc
  stimulation/stimulation_generalizedlangevin.cc
  )

set(LIBMULTISCALE_COUPLER_LIST_THERMAL_COUPLING
  "((ThermalFilterRestitution,THERMALFILTER,ATOMTYPE,CONTINUUMTYPE))"
  )

set(LIBMULTISCALE_COMPUTE_REF_INPUT_LIST_THERMAL_COUPLING
  "((ComputeSpatialFilter,SPATIAL_FILTER))"
  "((ComputeFMM,FMM))"
  "((ComputeThermalEnergy,ETHERMAL))"
  )

set(LIBMULTISCALE_STIMULATION_REF_INPUT_LIST_THERMAL_COUPLING
  "((StimulationThermostatFiltering, THERMOSTAT_FILTERING))"
  "((StimulationGeneralizedLangevin, GLE))"
  )

package_declare_sources(thermalcoupling ${LIBMULTISCALE_THERMAL_COUPLING_FILES})

set_module_headers_from_package(coupler thermalcoupling ${LIBMULTISCALE_COUPLER_HDRS_LIST_THERMAL_COUPLING})
declare_boost_list_from_package(coupler thermalcoupling ${LIBMULTISCALE_COUPLER_LIST_THERMAL_COUPLING})

set_module_headers_from_package(filter thermalcoupling ${LIBMULTISCALE_FILTER_HDRS_LIST_THERMAL_COUPLING})
declare_boost_list_from_package(compute_ref_input thermalcoupling ${LIBMULTISCALE_COMPUTE_REF_INPUT_LIST_THERMAL_COUPLING})

set_module_headers_from_package(stimulation thermalcoupling ${LIBMULTISCALE_STIMULATION_HDRS_LIST_THERMAL_COUPLING})
declare_boost_list_from_package(stimulation_ref_input thermalcoupling ${LIBMULTISCALE_STIMULATION_REF_INPUT_LIST_THERMAL_COUPLING})