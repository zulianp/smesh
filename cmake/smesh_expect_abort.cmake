# A death test (cmake -P): runs SMESH_COMMAND ("|"-separated) and passes only if it terminates
# within SMESH_TIMEOUT seconds, with a nonzero exit, its output matching SMESH_EXPECT. Output
# matching SMESH_SKIP (optional) skips it: exit code 77 (CMake 3.29 and later; the test's
# SKIP_REGULAR_EXPRESSION covers older ones). A command run under timeout passes its limit as
# SMESH_HANG (seconds): a run that lasts it was ended by timeout, whatever its exit (124, or 137
# when the launcher ignored SIGTERM and was killed), and fails, even if the message came first.
# Timed in whole seconds, it fails from SMESH_HANG - 1 on.
# Ended by a signal before it (CMake reports its name, not a number) is an abort.
string(REPLACE "|" ";" _command "${SMESH_COMMAND}")
string(TIMESTAMP _start "%s" UTC)
execute_process(COMMAND ${_command}
                RESULT_VARIABLE _result
                OUTPUT_VARIABLE _out
                ERROR_VARIABLE _err
                TIMEOUT ${SMESH_TIMEOUT})
string(TIMESTAMP _end "%s" UTC)
math(EXPR _seconds "${_end} - ${_start}")
message("${_out}${_err}")
if(DEFINED SMESH_SKIP AND NOT SMESH_SKIP STREQUAL "" AND "${_out}${_err}" MATCHES "${SMESH_SKIP}")
    if(CMAKE_VERSION VERSION_GREATER_EQUAL 3.29)
        cmake_language(EXIT 77)
    endif()
    return()
endif()
if(DEFINED SMESH_HANG)
    math(EXPR _hang_from "${SMESH_HANG} - 1")
endif()
if(DEFINED SMESH_HANG AND _seconds GREATER_EQUAL _hang_from)
    message(FATAL_ERROR "hung: ended by timeout after ${_seconds} s (limit ${SMESH_HANG} s), not by the abort: ${_result}")
endif()
if(_result EQUAL 124 OR _result MATCHES "timeout")
    message(FATAL_ERROR "did not terminate by itself: ${_result}")
endif()
if(_result EQUAL 0)
    message(FATAL_ERROR "exited with 0, expected an abort")
endif()
if(NOT "${_out}${_err}" MATCHES "${SMESH_EXPECT}")
    message(FATAL_ERROR "exited with ${_result}, but the output does not match the expected message")
endif()
message("terminated with ${_result} after ${_seconds} s and the expected message")
