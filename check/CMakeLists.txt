include(CTest)

if (FORTRAN AND NOT BUILD_EXTRA_UNIT_ONLY)
    set(CMAKE_Fortran_MODULE_DIRECTORY ${HIGHS_BINARY_DIR}/modules)
    add_executable(fortrantest TestFortranAPI.f90)
    if (NOT FAST_BUILD)
        target_link_libraries(fortrantest libhighs FortranHighs)
    else()
        target_link_libraries(fortrantest highs FortranHighs)
    endif()
    target_include_directories(fortrantest PUBLIC 
        ${PROJECT_SOURCE_DIR}/highs/interfaces
        ${PROJECT_SOURCE_DIR}/check)
endif()


if ((NOT FAST_BUILD OR ALL_TESTS) AND NOT (BUILD_EXTRA_UNIT_ONLY))
  # prepare Catch library
  set(CATCH_INCLUDE_DIR ${PROJECT_SOURCE_DIR}/extern/catch)
  add_library(Catch INTERFACE)
  target_include_directories(Catch INTERFACE ${CATCH_INCLUDE_DIR})

  configure_file(${PROJECT_SOURCE_DIR}/check/HCheckConfig.h.in ${HIGHS_BINARY_DIR}/HCheckConfig.h)

  FILE(WRITE ${CMAKE_BINARY_DIR}/testoptions.txt
  "mip_rel_gap=0.0
  mip_abs_gap=0.0")

  # Make test executable
  set(TEST_SOURCES
      TestAlienBasis.cpp
      TestBasis.cpp
      TestBasisSolves.cpp
      TestCallbacks.cpp
      TestCheckSolution.cpp
      TestCrossover.cpp
      TestDualize.cpp
      TestEkk.cpp
      TestFactor.cpp
      TestFilereader.cpp
      TestHighsCDouble.cpp
      TestHighsExternalDeps.cpp
      TestHighsGFkSolve.cpp
      TestHighsHash.cpp
      TestHighsHessian.cpp
      TestHighsIntegers.cpp
      TestHighsLinearSumBounds.cpp
      TestHighsModel.cpp
      TestHighsParallel.cpp
      TestHighsRbTree.cpp
      TestHighsSparseMatrix.cpp
      TestHighsVersion.cpp
      TestHiPdlp.cpp
      TestHSet.cpp
      TestICrash.cpp
      TestIis.cpp
      TestInfo.cpp
      TestIO.cpp
      TestIpm.cpp
      TestIpx.cpp
      TestLogging.cpp
      TestLpFileFormat.cpp
      TestLpModification.cpp
      TestLpOrientation.cpp
      TestLpSolvers.cpp
      TestLpValidation.cpp
      TestMain.cpp
      TestMipSolver.cpp
      TestModelProperties.cpp
      TestMultiObjective.cpp
      TestNames.cpp
      TestOptions.cpp
      TestPdlp.cpp
      TestPresolve.cpp
      TestPresolveRules.cpp
      TestQpOracle.cpp
      TestQpSolver.cpp
      TestRanging.cpp
      TestRays.cpp
      TestRunData.cpp
      TestSemiVariables.cpp
      TestSetup.cpp
      TestSolverSelect.cpp
      TestSort.cpp
      TestSparseGraphUtils.cpp
      TestSpecialLps.cpp
      TestSymmetry.cpp
      TestThrow.cpp
      TestTspSolver.cpp
      TestUserScale.cpp
      Avgas.cpp)


  if (HIPO)
      list(APPEND TEST_SOURCES TestHipo.cpp)
  endif()

  if (BUILD_EXTRA_UNIT_TESTS)
      list(APPEND CMAKE_MODULE_PATH "${PROJECT_SOURCE_DIR}/check/highs-unit-tests")
      message(STATUS "${PROJECT_SOURCE_DIR}/check/highs-unit-tests")
      include(highs-unit-tests)

      set(TEST_SOURCES ${TEST_SOURCES} ${HIGHS_EXTRA_UNIT_TESTS})
      message(STATUS ${TEST_SOURCES})
  endif()

  add_executable(unit_tests ${TEST_SOURCES})

  set_target_properties(unit_tests PROPERTIES UNITY_BUILD OFF)

  if (BUILD_SHARED_EXTRAS_LIB)
    # get output directory of highs_extras (regardless of platform)
    target_compile_definitions(unit_tests PRIVATE HIGHS_TEST_EXTRAS_DIR="$<TARGET_FILE_DIR:highs_extras>")
  endif()

  if (UNIX)
      target_compile_options(unit_tests PRIVATE "-Wno-unused-variable")
      target_compile_options(unit_tests PRIVATE "-Wno-unused-const-variable")
  endif()

  if (FAST_BUILD)
    target_link_libraries(unit_tests highs Catch)

    if (CUPDLP_GPU)
        # Link unit tests to cuda too!
        target_include_directories(unit_tests PRIVATE ${PROJECT_SOURCE_DIR}/highs/pdlp/cupdlp/cuda)
        set_target_properties(unit_tests PROPERTIES CUDA_SEPARABLE_COMPILATION ON)
        if (WIN32)
            target_link_libraries(unit_tests ${CUDA_LIBRARY})
        else()
            target_link_libraries(unit_tests ${CUDA_LIBRARY} m)
        endif()

        # If cudalin is used, link to cudalin too.
        if (NOT HIGHS_GPU_LIB)
            target_link_libraries(unit_tests cudalin)
        endif()
    endif()
  else()
    target_link_libraries(unit_tests libhighs Catch)
  endif()

  include(GNUInstallDirs)
  if(APPLE)
      set_target_properties(unit_tests PROPERTIES INSTALL_RPATH
      "@loader_path/../${CMAKE_INSTALL_LIBDIR};@loader_path")
  elseif(UNIX)
      cmake_path(RELATIVE_PATH CMAKE_INSTALL_FULL_LIBDIR
          BASE_DIRECTORY ${CMAKE_INSTALL_FULL_BINDIR}
          OUTPUT_VARIABLE libdir_relative_path)
      set_target_properties(unit_tests PROPERTIES 
      INSTALL_RPATH "$ORIGIN/${libdir_relative_path}")
  endif()


  # check the C API
  add_executable(capi_unit_tests TestCAPI.c)

  if (FAST_BUILD)
    target_link_libraries(capi_unit_tests highs)
  else()
    target_link_libraries(capi_unit_tests libhighs)
  endif()

  add_test(NAME capi_unit_tests COMMAND capi_unit_tests)

  # Check whether test executable builds OK.
  if ((NOT HIGHS_COVERAGE) AND
        (NOT BUILD_OPENBLAS OR
        (LINUX AND CMAKE_SYSTEM_PROCESSOR MATCHES "x86_64|amd64")))
    add_test(NAME unit-test-build
            COMMAND ${CMAKE_COMMAND}
                    --build ${HIGHS_BINARY_DIR}
                    --target unit_tests
                    #  --config ${CMAKE_BUILD_TYPE}
            )

    # Avoid that several build jobs try to concurretly build.
    set_tests_properties(unit-test-build
                        PROPERTIES
                        RESOURCE_LOCK unittestbin)

    # create a binary running all the tests in the executable
    add_test(NAME unit_tests_all COMMAND unit_tests)
    set_tests_properties(unit_tests_all
                        PROPERTIES
                        DEPENDS unit-test-build)
    set_tests_properties(unit_tests_all PROPERTIES TIMEOUT 10000) 
  else()
    add_test(NAME unit_tests_all COMMAND unit_tests)
    set_tests_properties(unit_tests_all PROPERTIES TIMEOUT 10000) 
  endif()

  # An individual test can be added with the command below but the approach
  # above with a single add_test for all the unit tests automatically detects all
  # TEST_CASEs in the source files specified in TEST_SOURCES. Do not define any
  # tests in TestMain.cpp and do not define CATCH_CONFIG_MAIN anywhere else.
  # add_test(NAME correct-print-test COMMAND unit_tests correct-print)

  # --------------------------------------
  # Another way of adding the tests. Needs a script from github repo and a
  # Catch2 installation. So add tests manually if there is no build issues.
  # catch_discover_tests(unit_test)

  # --------------------------------------
  # Run instance tests.
  #
  # define the set of feasible instances
  set(successInstances
      "25fv47\;3149\; 5.5018458883\;"
      "80bau3b\;3686\; 9.8722419241\;"
      "adlittle\;74\; 2.2549496316\;"
      "afiro\;22\;-4.6475314286\;"
      "etamacro\;532\;-7.5571523330\;"
      "greenbea\;5109\;-7.2555248130\;"
      "shell\;623\; 1.2088253460\;"
      "stair\;529\;-2.5126695119\;"
      "standata\;72\; 1.2576995000\;"
      "standgub\;68\; 1.2576995000\;"
      "standmps\;218\; 1.4060175000\;"
      )
  
   set(successRiscVInstances
      "25fv47\;3103\; 5.5018458\;"
      "80bau3b\;3705\; 9.8722419\;"
      "etamacro\;531\;-7.5571523\;"
      "greenbea\;5156\;-7.2555248\;"
      "stair\;531\;-2.5126695\;"
      "adlittle\;74\; 2.2549496\;"
      "afiro\;22\;-4.6475314\;"
      "shell\;623\; 1.2088253\;"
      "standata\;72\; 1.2576995\;"
      "standgub\;68\; 1.2576995\;"
      "standmps\;218\; 1.4060175\;"
   )

  set(infeasibleInstances
      "bgetam\;        infeasible"
      "box1\;          infeasible"
      "ex72a\;         infeasible"
      "forest6\;       infeasible"
      "galenet\;       infeasible"
      "gams10am\;      infeasible"
  #    "klein1\;        infeasible"
      "refinery\;      infeasible"
      "woodinfe\;      infeasible"
      )

  set(unboundedInstances
      "gas11\;         unbounded"
      )

  set(failInstances
      )

  set(mipInstances
      "small_mip\;3.2368421\;"
      "flugpl\;1201500\;"
      "lseu\;1120|1119.9999999\;"
      "egout\;(568.1007|568.1006999)\;"
      "gt2\;21166\;"
      "rgn\;82.19999\;"
      "bell5\;(8966406.49152|8966406.491519|8966406.49151)\;"
      "sp150x300d\;(69|68.9999999)\;"
      "p0548\;(8691|8690.9999999)\;"
      "dcmulti\;188182\;"
      )

  # define settings
  set(settings
      "--presolve=off"
      "--presolve=on"
      "--random_seed=1"
      "--random_seed=2"
      "--random_seed=3"
  #   "--random_seed=4"
  #   "--random_seed=5"
  #   "--parallel=on"
      )

  if ((CMAKE_SIZEOF_VOID_P EQUAL 4) OR
        (CMAKE_C_FLAGS MATCHES "-m32" OR CMAKE_CXX_FLAGS MATCHES "-m32"))
    set(IS_32 ON)
  else()
    set(IS_32 OFF)
  endif()

  if (UNIX AND NOT APPLE AND
        NOT CMAKE_CXX_COMPILER_ID STREQUAL "IntelLLVM"
        AND CMAKE_SYSTEM_PROCESSOR MATCHES "x86_64|amd64"
        AND NOT IS_32)
    if (CUPDLP_GPU)
        set(pdlpInstances
            "25fv47\; 5.501847\;"
            "adlittle\; 2.254949\;"
            "afiro\;-4.647531\;"
            "avgas\;-7.7499999\;"
            "blending\;-3.19999999\;"
            "chip\;-9.0000000\;"
            "e226\;-1.1638932\;"
            "scrs8\; 9.042968\;"
            "sctest\; 5.750000001\;"
            "shell\; 1.20882535\;"
            "stair\;-2.5126695\;"
            "standata\; 1.2576995\;"
            "standgub\; 1.2576994\;"
            )
    else() # CUPDLP_CPU
        # Trimmed so both GCC <= 14 and GCC 15 results match
        set(pdlpInstances
            "25fv47\; 5.50184\;"
            "adlittle\; 2.254949\;"
            "afiro\;-4.6475315\;"
            "avgas\;-7.7499999\;"
            "blending\;-3.1999999\;"
            "chip\;-8.9999999\;"
            "e226\;-1.16389\;"
            "scrs8\; 9.0429\;"
            "sctest\; 5.75000000\;"
            "shell\; 1.2088253\;"
            "stair\;-2.512669\;"
            "standata\; 1.2576994\;"
            "standgub\; 1.2576994\;"
            )
    endif()
  elseif(WIN32 AND NOT CMAKE_CXX_COMPILER_ID STREQUAL "IntelLLVM" AND
            NOT (CMAKE_SIZEOF_VOID_P EQUAL 4) AND
            CMAKE_SYSTEM_PROCESSOR MATCHES "AMD64|x86_64")
    if (CUPDLP_GPU)
        set(pdlpInstances
            "25fv47\; 5.50184\;"
            "adlittle\; 2.254949\;"
            "afiro\;-4.647531\;"
            "avgas\;-7.749999\;"
            "blending\;-3.19999999\;"
            "chip\;-9.0000000\;"
            "scrs8\; 9.0429693\;"
            "sctest\; 5.7500000\;"
            "shell\; 1.20882535\;"
            "stair\;-2.512669\;" # 96 release 95 debug
            "standata\; 1.2576995\;"
            "standgub\; 1.257699\;"
            )
    else() # CUPDLP_CPU
        # on windows e226 model status is unknown
        # on windows 25fv47 model status can be unknown, with objective 5.5018458957e+03
        set(pdlpInstances
            "25fv47\; 5.50184\;"
            "adlittle\; 2.254949\;"
            "afiro\;-4.647531504\;"
            "avgas\;-7.7499999\;"
            "blending\;-3.19999999\;"
            "chip\;-8.9999999\;"
            "scrs8\; 9.04297\;"
            "sctest\; 5.7500000\;"
            "shell\; 1.20882534\;"
            "stair\;-2.512669\;"
            "standata\; 1.25769\;"
            "standgub\; 1.25769\;"
            )
    endif()
  elseif(APPLE)
    set(pdlpInstances
        "25fv47\; 5.501846\;"
        "adlittle\; 2.254949\;"
        "afiro\;-4.647531\;"
        "avgas\;-7.7499999\;"
        "blending\;-3.19999999\;"
        "chip\;-8.9999999\;"
        "e226\;-1.16389\;"
        "scrs8\; 9.0429\;"
        "sctest\; 5.75000000\;"
        "shell\; 1.2088253\;"
        "stair\;-2.5126\;"
        "standata\; 1.2576994\;"
        "standgub\; 1.2576994\;"
    )
  endif()


  # The --presolve=off instance tests can check the exact number of simplex
  # iterations. That number depends on the compiler, its flags and the
  # target, so it is only checked for the builds the tables were made for.
  # Distributions that build with their own flags (e.g. Debian:
  # CMAKE_BUILD_TYPE=None, CMAKE_CXX_FLAGS="-O2 ...", -march=x86-64-v3)
  # check the model status and the objective value only, and run the
  # instance tests on every architecture.
  set(HIGHS_TEST_EXACT_ITERATIONS_DEFAULT ON)
  if (CMAKE_BUILD_TYPE STREQUAL "None" OR
      CMAKE_CXX_FLAGS MATCHES "-O[0-9sgz]|-march=|-mtune=|-mfma|-ffast-math|-ffp-contract" OR
      (CMAKE_CXX_FLAGS_RELEASE MATCHES "-O[0-9s]" AND NOT CMAKE_CXX_FLAGS_RELEASE MATCHES "-O3") OR
      CMAKE_CXX_COMPILER_ID STREQUAL "IntelLLVM" OR
      IS_32)
    set(HIGHS_TEST_EXACT_ITERATIONS_DEFAULT OFF)
  endif()
  option(HIGHS_TEST_EXACT_ITERATIONS
         "Check exact simplex iteration counts in the instance tests"
         ${HIGHS_TEST_EXACT_ITERATIONS_DEFAULT})
  message(STATUS "Check exact iteration counts: ${HIGHS_TEST_EXACT_ITERATIONS}")

  # define a macro to add tests
  #
  # add_instancetests takes an instance group and a status
  # that the solver should report as arguments
  macro(add_instancetests instances solutionstatus)
  # loop over the instances
  foreach(instance ${${instances}})
      # add default tests
      # treat the instance as a tuple (list) of two values
      list(GET instance 0 name)
      list(GET instance 1 iter)

      if(${solutionstatus} STREQUAL "Optimal")
          list(GET instance 2 optval)
      endif()

      # specify the instance and the settings load command
      if(ZLIB AND ZLIB_FOUND AND EXISTS "${PROJECT_SOURCE_DIR}/check/instances/${name}.mps.gz")
        set(inst "${PROJECT_SOURCE_DIR}/check/instances/${name}.mps.gz")
      else()
        set(inst "${PROJECT_SOURCE_DIR}/check/instances/${name}.mps")
      endif()

      # loop over all settings
      foreach(setting ${settings})
          if (FAST_BUILD)
            add_test(NAME ${name}${setting} COMMAND $<TARGET_FILE:highs-bin> ${setting}
                ${inst})
          else()
            add_test(NAME ${name}${setting} COMMAND $<TARGET_FILE:highs> ${setting}
                ${inst})
          endif()

          set_tests_properties (${name}${setting} PROPERTIES
                  DEPENDS unit_tests_all)
          set_tests_properties (${name}${setting} PROPERTIES
                  PASS_REGULAR_EXPRESSION
                  "Model status        : ${solutionstatus}")

          if(${solutionstatus} STREQUAL "Optimal")
              if(${setting} STREQUAL "--presolve=off" AND
                HIGHS_TEST_EXACT_ITERATIONS)
                  set_tests_properties (${name}${setting} PROPERTIES
                          PASS_REGULAR_EXPRESSION
                          "Simplex   iterations: ${iter}\nObjective value     : ${optval}")
              elseif(HIGHS_TEST_EXACT_ITERATIONS)
                  set_tests_properties (${name}${setting} PROPERTIES
                          PASS_REGULAR_EXPRESSION
                          "Objective value     : ${optval}")
              else()
                  # the last digits of the printed objective can differ
                  # between targets: compare 7 decimal places
                  string(REGEX REPLACE "^( *-?[0-9]+\\.[0-9][0-9][0-9][0-9][0-9][0-9][0-9]).*$"
                         "\\1" optval_7 "${optval}")
                  set_tests_properties (${name}${setting} PROPERTIES
                          PASS_REGULAR_EXPRESSION
                          "Objective value     : ${optval_7}")
              endif()
          endif()
      endforeach(setting)
  endforeach(instance)
  endmacro(add_instancetests)

  # add tests for success and fail instances
  if (NOT HIGHS_TEST_EXACT_ITERATIONS)
    # only status and objective are checked, which hold on every target
    add_instancetests(successInstances "Optimal")
  elseif (APPLE AND (${CMAKE_SYSTEM_PROCESSOR} STREQUAL "arm64"))
    # without floating-point contraction (see the top-level CMakeLists.txt),
    # macOS on arm64 gives the same iteration counts as x86-64
    add_instancetests(successInstances "Optimal")
  elseif(LINUX AND ${CMAKE_SYSTEM_PROCESSOR} MATCHES "riscv(32|64)")
    if(${CMAKE_SYSTEM_PROCESSOR} MATCHES "riscv64")
        add_instancetests(successRiscVInstances "Optimal")
    endif()
  elseif(NOT (CMAKE_SYSTEM_PROCESSOR MATCHES "arm|aarch64") AND
             NOT IS_32)
    add_instancetests(successInstances "Optimal")
  endif()

  add_instancetests(failInstances "Fail")
  add_instancetests(infeasibleInstances "Infeasible")
  add_instancetests(unboundedInstances "Unbounded")


  foreach(instance ${mipInstances})
      list(GET instance 0 name)
      list(GET instance 1 optval)
      # specify the instance and the settings load command
      set(inst "${PROJECT_SOURCE_DIR}/check/instances/${name}.mps")

      foreach(setting ${settings})
          if (FAST_BUILD)
            add_test(NAME ${name}${setting} COMMAND $<TARGET_FILE:highs-bin> ${setting} 
                --options_file ${CMAKE_BINARY_DIR}/testoptions.txt ${inst})
          else()
            add_test(NAME ${name}${setting} COMMAND $<TARGET_FILE:highs> ${setting}
                --options_file ${CMAKE_BINARY_DIR}/testoptions.txt ${inst})
          endif()

          set_tests_properties (${name}${setting} PROPERTIES
                  DEPENDS unit_tests_all)

          set_tests_properties (${name}${setting} PROPERTIES
                  PASS_REGULAR_EXPRESSION
                  "Status            Optimal\n  Primal bound      ${optval}.*\n  Dual bound        ${optval}.*\n  Solution status   feasible\n                    ${optval}.* \\(objective\\)"
                  FAIL_REGULAR_EXPRESSION
                  "Solution status   infeasible")

      endforeach(setting)
  endforeach(instance)

  # LPs in the MIP solver go through solver selection with the fitted models
  # (1 and 2) and with IPM forced (6 is HiPO, or IPX without it). Strategy 0
  # is the default tested above
  foreach(strategy 1 2 6)
      set(select_options ${CMAKE_BINARY_DIR}/testoptions_select_${strategy}.txt)
      FILE(WRITE ${select_options}
      "mip_rel_gap=0.0
      mip_abs_gap=0.0
      solver_select_strategy=${strategy}")
      foreach(instance ${mipInstances})
          list(GET instance 0 name)
          list(GET instance 1 optval)
          set(inst "${PROJECT_SOURCE_DIR}/check/instances/${name}.mps")
          set(test_name ${name}--solver_select_strategy=${strategy})
          if (FAST_BUILD)
            add_test(NAME ${test_name} COMMAND $<TARGET_FILE:highs-bin>
                --options_file ${select_options} ${inst})
          else()
            add_test(NAME ${test_name} COMMAND $<TARGET_FILE:highs>
                --options_file ${select_options} ${inst})
          endif()
          set_tests_properties (${test_name} PROPERTIES
                  DEPENDS unit_tests_all
                  PASS_REGULAR_EXPRESSION
                  "Status            Optimal\n  Primal bound      ${optval}.*\n  Dual bound        ${optval}.*\n  Solution status   feasible\n                    ${optval}.* \\(objective\\)"
                  FAIL_REGULAR_EXPRESSION
                  "Solution status   infeasible")
      endforeach(instance)
  endforeach(strategy)

  # PDLP stops at a relative tolerance, so the printed objective depends on
  # the target and flags: only run these tests where the values were made
  if(FAST_BUILD AND HIGHS_TEST_EXACT_ITERATIONS)
    foreach(instance_pdlp ${pdlpInstances})
        # add default tests
        # treat the instance as a tuple (list) of two values
        list(GET instance_pdlp 0 name_pdlp)
        list(GET instance_pdlp 1 optval)

        set(inst_pdlp "${PROJECT_SOURCE_DIR}/check/instances/${name_pdlp}.mps")

        add_test(NAME ${name_pdlp}-pdlp-no-presolve COMMAND $<TARGET_FILE:highs-bin> "--solver=pdlp"
            "--presolve=off" ${inst_pdlp})

        set_tests_properties (${name_pdlp}-pdlp-no-presolve PROPERTIES
            PASS_REGULAR_EXPRESSION
            "Model status        : Optimal")

        set_tests_properties (${name_pdlp}-pdlp-no-presolve PROPERTIES
            PASS_REGULAR_EXPRESSION
            "Objective value     : ${optval}")
    endforeach(instance_pdlp)
  endif()

endif()

if (BUILD_EXTRA_PROBLEM_SET)
    list(APPEND CMAKE_MODULE_PATH "${PROJECT_SOURCE_DIR}/check/highs-problem-set")
    message(STATUS "${PROJECT_SOURCE_DIR}/check/highs-problem-set")
    include(highs-problem-set)
endif()

if (BUILD_EXTRA_UNIT_TESTS AND BUILD_EXTRA_UNIT_ONLY)
    # prepare Catch library
    set(CATCH_INCLUDE_DIR ${PROJECT_SOURCE_DIR}/extern/catch)
    add_library(Catch INTERFACE)
    target_include_directories(Catch INTERFACE ${CATCH_INCLUDE_DIR})


    list(APPEND CMAKE_MODULE_PATH "${PROJECT_SOURCE_DIR}/check/highs-unit-tests")
    message(STATUS "${PROJECT_SOURCE_DIR}/check/highs-unit-tests")
    include(highs-unit-tests)

    set(TEST_SOURCES TestMain.cpp ${HIGHS_EXTRA_UNIT_TESTS})
    message(STATUS ${TEST_SOURCES})

    add_executable(unit_tests_extra ${TEST_SOURCES})
    target_link_libraries(unit_tests_extra Catch)

    if (BUILD_CXX)
        configure_file(${PROJECT_SOURCE_DIR}/check/HCheckConfig.h.in ${HIGHS_BINARY_DIR}/HCheckConfig.h)
        target_link_libraries(unit_tests_extra highs)
    endif()

    add_test(NAME unit-test-extra-build
          COMMAND ${CMAKE_COMMAND}
                  --build ${HIGHS_BINARY_DIR}
                  --target unit_tests_extra
                  #  --config ${CMAKE_BUILD_TYPE}
          )

    # Avoid that several build jobs try to concurretly build.
    set_tests_properties(unit-test-extra-build
                        PROPERTIES
                        RESOURCE_LOCK unittestbin)

    # create a binary running all the tests in the executable
    add_test(NAME unit_tests_extra COMMAND unit_tests_extra --success)
    set_tests_properties(unit_tests_extra
                        PROPERTIES
                        DEPENDS unit-test-extra-build)
    set_tests_properties(unit_tests_extra PROPERTIES TIMEOUT 10000) 

    if (CUPDLP_GPU)
        set_target_properties(unit_tests_extra PROPERTIES CUDA_SEPARABLE_COMPILATION ON)
        target_link_libraries(unit_tests_extra ${CUDA_LIBRARY})

        add_executable(cublas_example cublas_example.cpp)
        set_target_properties(cublas_example PROPERTIES CUDA_SEPARABLE_COMPILATION ON)
        target_link_libraries(cublas_example ${CUDA_LIBRARY})

        add_executable(cublas_gpu_start cublas_gpu_start.cpp)
        set_target_properties(cublas_gpu_start PROPERTIES CUDA_SEPARABLE_COMPILATION ON)
        target_link_libraries(cublas_gpu_start ${CUDA_LIBRARY})
    endif()

endif()
