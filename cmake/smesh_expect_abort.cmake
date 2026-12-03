# A death test (cmake -P): runs SMESH_COMMAND ("|"-separated) and passes only if it terminates
# within SMESH_TIMEOUT seconds, with a nonzero exit, its output matching SMESH_EXPECT.
string(REPLACE "|" ";" _command "${SMESH_COMMAND}")
execute_process(COMMAND ${_command}
                RESULT_VARIABLE _result
                OUTPUT_VARIABLE _out
                ERROR_VARIABLE _err
                TIMEOUT ${SMESH_TIMEOUT})
message("${_out}${_err}")
if(NOT _result MATCHES "^-?[0-9]+$")
    message(FATAL_ERROR "did not terminate by itself: ${_result}")
endif()
if(_result EQUAL 0)
    message(FATAL_ERROR "exited with 0, expected an abort")
endif()
if(NOT "${_out}${_err}" MATCHES "${SMESH_EXPECT}")
    message(FATAL_ERROR "exited with ${_result}, but the output does not match: ${SMESH_EXPECT}")
endif()
message("terminated with ${_result} and the expected message")
