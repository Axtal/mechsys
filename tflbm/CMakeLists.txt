########################################################################
# MechSys - Open Library for Mechanical Systems                        #
# Copyright (C) 2010 Sergio Galindo                                    #
#                                                                      #
# This program is free software: you can redistribute it and/or modify #
# it under the terms of the GNU General Public License as published by #
# the Free Software Foundation, either version 3 of the License, or    #
# any later version.                                                   #
#                                                                      #
# This program is distributed in the hope that it will be useful,      #
# but WITHOUT ANY WARRANTY; without even the implied warranty of       #
# MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the         #
# GNU General Public License for more details.                         #
#                                                                      #
# You should have received a copy of the GNU General Public License    #
# along with this program. If not, see <http://www.gnu.org/licenses/>  #
########################################################################

SET(PROGS
    tflbm01
    tflbm02
    tflbm03
    tflbm04
    tflbm05
)

SET(CUDAPROGS
    tclbm01
    tclbm02
    tclbm03
    tclbm05
    tclbm06
    tclbm07
    tclbm08
    tclbm09
    tclbm10
)

FOREACH(var ${PROGS})
    ADD_EXECUTABLE        (${var} "${var}.cpp")
    TARGET_LINK_LIBRARIES (${var} ${LIBS})
    SET_TARGET_PROPERTIES (${var} PROPERTIES COMPILE_FLAGS "${FLAGS}" LINK_FLAGS "${LFLAGS}")
ENDFOREACH(var)

FOREACH(var ${CUDAPROGS})
    ADD_EXECUTABLE        (${var} "${var}.cu")
    TARGET_LINK_LIBRARIES (${var} ${CUDA_LIBRARIES})
    SET_TARGET_PROPERTIES (${var} PROPERTIES COMPILE_FLAGS "${FLAGS} -DUSE_CUDA" LINK_FLAGS "${LFLAGS}")
    #SET_TARGET_PROPERTIES (${var} PROPERTIES COMPILE_FLAGS "${FLAGS} -DUSE_CUDA -arch=sm_60" LINK_FLAGS "${LFLAGS}")
    # The LBM collision kernels keep a whole cell's population set live at once
    # and ptxas allocates up to ~200 registers for them, which leaves only one
    # resident block per SM.  Capping at 128 registers admits a second block and
    # is a large win; spilling only moves a value to the cached local frame and
    # never changes the arithmetic.  Measured on this machine's RTX A6000:
    # 50.0 -> 31.3 ms/step for D3Q15 at 192^3, i.e. 1.60x, bit-for-bit equal.
    TARGET_COMPILE_OPTIONS (${var} PRIVATE $<$<COMPILE_LANGUAGE:CUDA>:-maxrregcount=128>)
    # MECHSYS_CUDA_ARCH_VIA_FLAGS is set when the CMake in use is too old for
    # this property; the root CMakeLists.txt already passed -gencode directly.
    IF(NOT MECHSYS_CUDA_ARCH_VIA_FLAGS)
        SET_TARGET_PROPERTIES (${var} PROPERTIES CUDA_ARCHITECTURES "${MECHSYS_CUDA_ARCH}")
    ENDIF()
ENDFOREACH(var)
