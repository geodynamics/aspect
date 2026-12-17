# ------------------------------------------------------
#
# SPDX-License-Identifier: GPL-2.0-or-later
#
# SPDX-FileCopyrightText: Copyright (C) 2026 by the ASPECT authors.
#
# This file is part of ASPECT.
#
# Detailed license information governing the source code and
# contributions can be found in the folder LICENSES and in
# LICENSE and CONTRIBUTING.md at the top level directory.
#
# ------------------------------------------------------

# Exercise the executable: this also checks that the parsed thread count
# reaches deal.II's threading backend, rather than only testing conversion.
function(check_threads expected_threads)
  execute_process(COMMAND "${ASPECT_BINARY}" ${ARGN} --version
                  RESULT_VARIABLE result
                  OUTPUT_VARIABLE output
                  ERROR_VARIABLE error
                  TIMEOUT 30)
  if(NOT result EQUAL 0)
    message(FATAL_ERROR "ASPECT ${ARGN} failed (${result}):\n${output}\n${error}")
  endif()
  if(expected_threads EQUAL 1)
    if(output MATCHES "using [0-9]+ threads")
      message(FATAL_ERROR "Expected a single thread for ${ARGN}:\n${output}")
    endif()
  elseif(NOT output MATCHES "using ${expected_threads} threads")
    message(FATAL_ERROR "Expected ${expected_threads} threads for ${ARGN}:\n${output}")
  endif()
endfunction()

# Bound automatic selection so the test is independent of the host's CPU count
# and of any DEAL_II_NUM_THREADS inherited from the test runner.
set(ENV{DEAL_II_NUM_THREADS} 2)
check_threads(1)
check_threads(1 -j 1)
check_threads(2 -j 2)
check_threads(2 -j2)
check_threads(2 -j12)
check_threads(2 -j=2)
check_threads(2 --threads 2)
check_threads(2 --threads=2)
check_threads(2 -j 002)
check_threads(2 -j)
check_threads(2 --threads)

# The environment remains an upper bound for explicit counts.
check_threads(2 -j 3)
check_threads(2 --threads=2147483647)
set(ENV{DEAL_II_NUM_THREADS} 3)
check_threads(2 -j 2)
set(ENV{DEAL_II_NUM_THREADS} 1)
check_threads(1 --threads=2)

# Bare options must leave parameter file names untouched, including names
# starting with a digit. Use parameter output to avoid running a simulation.
file(WRITE "${CMAKE_CURRENT_BINARY_DIR}/2026-threads.prm" "set Dimension = 2\n")
foreach(option -j --threads -j2 -j=2)
  execute_process(COMMAND "${ASPECT_BINARY}" --output-json ${option} 2026-threads.prm
                  RESULT_VARIABLE result
                  OUTPUT_VARIABLE output
                  ERROR_VARIABLE error
                  TIMEOUT 30)
  if(NOT result EQUAL 0 OR NOT output MATCHES "\"Dimension\"")
    message(FATAL_ERROR "Parameter file was not preserved for ${option}:\n${output}\n${error}")
  endif()
endforeach()

# Reading parameters from stdin must still recognize the -- marker.
execute_process(COMMAND "${ASPECT_BINARY}" --output-json -j 2 --
                INPUT_FILE "${CMAKE_CURRENT_BINARY_DIR}/2026-threads.prm"
                RESULT_VARIABLE result
                OUTPUT_VARIABLE output
                ERROR_VARIABLE error
                TIMEOUT 30)
if(NOT result EQUAL 0 OR NOT output MATCHES "\"Dimension\"")
  message(FATAL_ERROR "Reading parameters from stdin failed:\n${output}\n${error}")
endif()

# Thread options before --test must leave Catch's arguments untouched.
execute_process(COMMAND "${ASPECT_BINARY}" -j 2 --test "floating point check example"
                RESULT_VARIABLE result
                OUTPUT_VARIABLE output
                ERROR_VARIABLE error
                TIMEOUT 30)
if(NOT result EQUAL 0 OR NOT output MATCHES "All tests passed")
  message(FATAL_ERROR "--test arguments were not preserved:\n${output}\n${error}")
endif()

# Reject zero, signs, non-integers, and values beyond the signed int range.
# Malformed attached short options are rejected as unknown
# formats, while equals forms reach the thread count validation.
foreach(value 0 -1 +2 2x 2.5 2147483648 4294967295 4294967296 999999999999999999999999)
  foreach(option "-j${value}" "-j=${value}" "--threads=${value}")
    set(expected_error "Invalid thread count")
    if(option STREQUAL "-j2x" OR option STREQUAL "-j2.5")
      set(expected_error "Invalid threading option")
    endif()
    execute_process(COMMAND "${ASPECT_BINARY}" "${option}" --version
                    RESULT_VARIABLE result
                    OUTPUT_VARIABLE output
                    ERROR_VARIABLE error
                    TIMEOUT 30)
    if(NOT result EQUAL 1 OR NOT error MATCHES "${expected_error}")
      message(FATAL_ERROR "Expected '${expected_error}' for ${option} (${result}):\n${output}\n${error}")
    endif()
  endforeach()
endforeach()

foreach(option -j --threads)
  foreach(value 0 -1 +2 2147483648 4294967295 999999999999999999999999)
    execute_process(COMMAND "${ASPECT_BINARY}" ${option} ${value} --version
                    RESULT_VARIABLE result
                    OUTPUT_VARIABLE output
                    ERROR_VARIABLE error
                    TIMEOUT 30)
    if(NOT result EQUAL 1 OR NOT error MATCHES "Invalid thread count")
      message(FATAL_ERROR "Expected a thread count error for ${option} ${value}:\n${output}\n${error}")
    endif()
  endforeach()
endforeach()

# Empty values and quoted whitespace must also be rejected.
foreach(option -j= --threads= "-j= 2" "--threads= 2" "-j=2 " "--threads=2 ")
  execute_process(COMMAND "${ASPECT_BINARY}" ${option} --version
                  RESULT_VARIABLE result
                  OUTPUT_VARIABLE output
                  ERROR_VARIABLE error
                  TIMEOUT 30)
  if(NOT result EQUAL 1 OR NOT error MATCHES "Invalid thread count")
    message(FATAL_ERROR "Expected a thread count error for ${option}:\n${output}\n${error}")
  endif()
endforeach()
