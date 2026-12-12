file(GLOB_RECURSE TEST_SRC "*.cpp")

add_custom_target(feature_tests)
set(REPORT_DIR "${CMAKE_BINARY_DIR}/tests/reports")
set(TEST_BIN_DIR "${CMAKE_BINARY_DIR}/tests/feature/bin")
foreach(test ${TEST_SRC})
	# the tests of a class live in one <class>.cpp; a topic file (<class>.<topic>.cpp) is only for a test file that would otherwise pass ~1k lines
	# LAST_ONLY keeps the topic in the target name (grid.volume_consistency.cpp -> ftest_grid.volume_consistency)
	cmake_path(GET test STEM LAST_ONLY testname)
	set(name "ftest_${testname}")
	add_executable("${name}" ${test})
	target_link_libraries("${name}" Catch2::Catch2WithMain libausaxs ausaxs_test_support)
	target_include_directories("${name}" PRIVATE "${CMAKE_SOURCE_DIR}/tests/feature" "${CMAKE_SOURCE_DIR}/tests")
	set_target_properties("${name}" PROPERTIES 
		RUNTIME_OUTPUT_DIRECTORY "${TEST_BIN_DIR}"
	)
	target_compile_options("${name}" PRIVATE ${AUSAXS_TEST_FLAGS})
	add_dependencies(feature_tests "${name}")
	catch_discover_tests("${name}" 
		TEST_SPEC "~[slow] ~[broken] ~[manual]" 
		ADD_TAGS_AS_LABELS
		WORKING_DIRECTORY "${TEST_BIN_DIR}"
		REPORTER junit
		OUTPUT_DIR ${REPORT_DIR}
		OUTPUT_SUFFIX ".xml"
	)
endforeach()

# since the tests are run in the TEST_BIN_DIR directory, we have to create a symbolic link from there to the test files
add_custom_command(TARGET feature_tests POST_BUILD
	COMMAND ${CMAKE_COMMAND} -E make_directory "${REPORT_DIR}"
	COMMAND ${CMAKE_COMMAND} -E make_directory "${TEST_BIN_DIR}/tests"
	COMMAND ${CMAKE_COMMAND} -E create_symlink "${CMAKE_SOURCE_DIR}/tests/files" "${TEST_BIN_DIR}/tests/files"
)
