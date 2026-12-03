# A death test (cmake -P): runs SMESH_COMMAND ("|"-separated) and passes only if it terminates
# within SMESH_TIMEOUT seconds, with a nonzero exit, its output matching SMESH_EXPECT. Output
# matching SMESH_SKIP (optional) skips it: exit code 77 (CMake 3.29 and later; the test's
# SKIP_REGULAR_EXPRESSION covers older ones).
string(REPLACE "|" ";" _command "${SMESH_COMMAND}")
execute_process(COMMAND ${_command}
                RESULT_VARIABLE _result
                OUTPUT_VARIABLE _out
                ERROR_VARIABLE _err
                TIMEOUT ${SMESH_TIMEOUT})
message("${_out}${_err}")
if(DEFINED SMESH_SKIP AND NOT SMESH_SKIP STREQUAL "" AND "${_out}${_err}" MATCHES "${SMESH_SKIP}")
    if(CMAKE_VERSION VERSION_GREATER_EQUAL 3.29)
        cmake_language(EXIT 77)
    endif()
    return()
endif()
if(NOT _result MATCHES "^-?[0-9]+$")
    message(FATAL_ERROR "did not terminate by itself: ${_result}")
endif()
if(_result EQUAL 0)
    message(FATAL_ERROR "exited with 0, expected an abort")
endif()
if(_result EQUAL 124)
    message(FATAL_ERROR "timed out (124): ended by timeout, not by the abort")
endif()
if(NOT "${_out}${_err}" MATCHES "${SMESH_EXPECT}")
    message(FATAL_ERROR "exited with ${_result}, but the output does not match the expected message")
endif()
message("terminated with ${_result} and the expected message")
