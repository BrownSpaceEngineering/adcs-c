cmake_minimum_required(VERSION 3.20)

project(ADCSTest)
set(EXECUTABLE adcs-test)

set(CMAKE_EXPORT_COMPILE_COMMANDS ON)

set(CMAKE_C_STANDARD 99)
set(CMAKE_C_STANDARD_REQUIRED ON)
set(CMAKE_C_EXTENSIONS OFF)

# glob CMSIS-DSP library sources only (skip Examples/ComputeLibrary/Lapack, which need embedded/ARM-only headers)
file(GLOB_RECURSE SRC CONFIGURE_DEPENDS linalg/Source/*.c)
# each Source/<Group> folder has an amalgamation file (e.g. BasicMathFunctions.c) that #includes
# every arm_*.c in that folder, so compiling the individual arm_*.c files too causes duplicate symbols
list(FILTER SRC EXCLUDE REGEX "/Source/[^/]+/arm_[^/]*\\.c$")
# exclude underscore-prefixed files: these are #include-only fragments (e.g. Neon kernel templates),
# not standalone translation units, and fail to compile on their own
list(FILTER SRC EXCLUDE REGEX "/_[^/]*\\.c$")
# manual specified sources:
set(ADCS_SRC src/main.c src/test.c src/quat.c src/laextension.c src/bdot.c src/body.c src/pointing_error.c src/ecef2eci.c src/filters.c src/iterate.c src/kepler.c src/magnetosphere.c src/moments2currents.c src/orbital2eci.c src/pd.c src/photodiode_determination.c src/quest.c src/sensor_frames.c src/sunvec.c src/torque2moments.c src/sgp4_init.c src/sgp4_propagate.c src/sgp4_step.c src/newpointing.c)
list(APPEND SRC ${ADCS_SRC})
# extra warnings on our own code only (CMSIS is noisy). -Wshadow / -Wfloat-equal match the PVDX
# firmware build, which compiles with -Werror.
set_source_files_properties(${ADCS_SRC} PROPERTIES COMPILE_OPTIONS "-Wall;-Wextra;-Wshadow;-Wfloat-equal")
set(CMAKE_C_FLAGS_DEBUG "-Wall -Wextra -Wpedantic -g" CACHE STRING "" FORCE)
set(CMAKE_C_FLAGS_RELEASE "-O3 -DNDEBUG" CACHE STRING "" FORCE)

add_executable(${EXECUTABLE} ${SRC})
target_include_directories(${EXECUTABLE} PRIVATE .)
target_include_directories(${EXECUTABLE} PRIVATE linalg
    linalg/Include
    linalg/PrivateInclude
    linalg/LinearAlgebra
    linalg/Lapack/Blas
    linalg/Lapack/F2c
    linalg/Lapack/Include
    linalg/Lapack/Install
    linalg/Lapack/Scr
)

target_link_libraries(adcs-test m)

target_compile_definitions(${EXECUTABLE} PRIVATE __GNUC_PYTHON__)

# Host closed loop / PIL plant (tools/plant_sim.c + src/plant.c). Ground-side only: plant.c and
# tle_fit.c are excluded from the firmware build in adcs.mk.
set(PLANT_SRC ${SRC})
list(REMOVE_ITEM PLANT_SRC src/main.c src/test.c)
list(APPEND PLANT_SRC src/plant.c src/plant_args.c src/tle_fit.c tools/plant_sim.c)
set_source_files_properties(src/plant.c src/plant_args.c src/tle_fit.c tools/plant_sim.c PROPERTIES COMPILE_OPTIONS "-Wall;-Wextra;-Wshadow;-Wfloat-equal")
add_executable(adcs-plant-sim ${PLANT_SRC})
target_include_directories(adcs-plant-sim PRIVATE . linalg linalg/Include linalg/PrivateInclude)
target_link_libraries(adcs-plant-sim m)
target_compile_definitions(adcs-plant-sim PRIVATE __GNUC_PYTHON__ ADCS_GAIN_OVERRIDE)

# Host replica of the PVDXos PLANT_SIM dev-board build (adcs_mock.c config + adcs_task.c TLE / UTC glue)
set(FSW_MOCK_SRC ${PLANT_SRC})
list(REMOVE_ITEM FSW_MOCK_SRC tools/plant_sim.c)
list(APPEND FSW_MOCK_SRC tools/pvdxos/fsw_mock_host.c)
add_executable(adcs-fsw-mock ${FSW_MOCK_SRC})
target_include_directories(adcs-fsw-mock PRIVATE . linalg linalg/Include linalg/PrivateInclude)
target_link_libraries(adcs-fsw-mock m)
target_compile_definitions(adcs-fsw-mock PRIVATE __GNUC_PYTHON__)

# expose headers in an include directory if desired:
# target_include_directories(${EXECUTABLE} PUBLIC include)

# Monte Carlo on the FULL PVDXos ADCS task (tools/pvdxos/host): plant_sim.c driving the real adcs_task.c, utc.c and
# uplink_parse.c from a PVDXosV2 checkout (PVDXOS_DIR), with stand-ins for the drivers / RTOS (host/shim). The
# PVDXos code includes the ADCS library as libraries/adcs/...: a generated directory points that at THIS tree, so
# the stale submodule copy in the PVDXos checkout is never used.
# Set once per build directory: cmake -B build -DPVDXOS_DIR=/path/to/PVDXosV2 (the branch with the ADCS uplink handling)
set(PVDXOS_DIR "" CACHE PATH "PVDXosV2 checkout for adcs-plant-sim-fsw")
if(EXISTS "${PVDXOS_DIR}/src/tasks/adcs/adcs_task.c")
  set(FSW_INC_DIR ${CMAKE_BINARY_DIR}/fsw_inc)
  file(MAKE_DIRECTORY ${FSW_INC_DIR}/libraries)
  file(CREATE_LINK ${CMAKE_SOURCE_DIR} ${FSW_INC_DIR}/libraries/adcs SYMBOLIC)
  file(GLOB_RECURSE PVDXOS_HEADERS LIST_DIRECTORIES false "${PVDXOS_DIR}/src/*.h")
  set(PVDXOS_INC_DIRS "")
  foreach(h ${PVDXOS_HEADERS})
    get_filename_component(d ${h} DIRECTORY)
    if(NOT d MATCHES "/libraries/adcs")
      list(APPEND PVDXOS_INC_DIRS ${d})
    endif()
  endforeach()
  list(REMOVE_DUPLICATES PVDXOS_INC_DIRS)
  set(FSW_HOST_SRC tools/pvdxos/host/fsw_task_host.c tools/pvdxos/host/fsw_adcs_task_host.c
      tools/pvdxos/host/fsw_utc_host.c ${PVDXOS_DIR}/src/tasks/cfdp/uplink_parse.c)
  set(FSW_SIM_SRC ${PLANT_SRC} ${FSW_HOST_SRC})
  add_executable(adcs-plant-sim-fsw ${FSW_SIM_SRC})
  target_include_directories(adcs-plant-sim-fsw PRIVATE . linalg linalg/Include linalg/PrivateInclude)
  target_link_libraries(adcs-plant-sim-fsw m)
  target_compile_definitions(adcs-plant-sim-fsw PRIVATE __GNUC_PYTHON__ ADCS_GAIN_OVERRIDE PLANT_FSW_TASK)
  # PVDXos files only: shim first, then the generated libraries/adcs, then PVDXos' own source dirs (as its Makefile)
  set_source_files_properties(${FSW_HOST_SRC} PROPERTIES
      INCLUDE_DIRECTORIES "${CMAKE_SOURCE_DIR}/tools/pvdxos/host/shim;${FSW_INC_DIR};${PVDXOS_DIR}/src;${PVDXOS_INC_DIRS};${CMAKE_SOURCE_DIR}"
      COMPILE_DEFINITIONS "DEVBUILD;PVDXOS_ADCS_TASK_C=\"${PVDXOS_DIR}/src/tasks/adcs/adcs_task.c\";PVDXOS_UTC_C=\"${PVDXOS_DIR}/src/misc/utc/utc.c\""
      COMPILE_OPTIONS "-idirafter;${PVDXOS_DIR}/bootloader/src")
else()
  message(STATUS "adcs-plant-sim-fsw not built: no PVDXosV2 checkout at PVDXOS_DIR=${PVDXOS_DIR}")
endif()
