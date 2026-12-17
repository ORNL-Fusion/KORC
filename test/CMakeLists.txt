add_library(fruit ${CMAKE_CURRENT_SOURCE_DIR}/fruit/fruit.f90)

add_executable (xtest)
target_sources(xtest

               PRIVATE

               $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}/korc_test.f90>
               $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}/test_io.f90>
               $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}/test_hpc.f90>
               $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}/test_random.f90>
)
target_link_libraries (xtest

                       PUBLIC

                       korc
                       fruit
)

set_property(TARGET xtest PROPERTY LINKER_LANGUAGE Fortran)

set(TEST_ENV
  "OMP_NUM_THREADS=1"
  "HDF5_USE_FILE_LOCKING=FALSE"
  "LSAN_OPTIONS=suppressions=${CMAKE_SOURCE_DIR}/test/lsan.supp"
)

set(TEST_WRAPPER "")
if(SANITIZE_ADDRESS AND CMAKE_SYSTEM_NAME STREQUAL "Linux")
  set(TEST_WRAPPER "setarch ${CMAKE_SYSTEM_PROCESSOR} -R")
endif()

configure_file(${CMAKE_SOURCE_DIR}/test/egyro/korc_egyro.sh.in ${CMAKE_BINARY_DIR}/egyro_test/korc_egyro.sh)
configure_file(${CMAKE_SOURCE_DIR}/test/elong_trans/korc_elong_trans.sh.in ${CMAKE_BINARY_DIR}/elong_trans_test/korc_elong_trans.sh)
configure_file(${CMAKE_SOURCE_DIR}/test/TGLF_DRR/korc_TGLF_DRR.sh.in ${CMAKE_BINARY_DIR}/TGLF_DRR_test/korc_TGLF_DRR.sh)
configure_file(${CMAKE_SOURCE_DIR}/test/mars/korc_mars.sh.in ${CMAKE_BINARY_DIR}/mars_test/korc_mars.sh)
#configure_file(${CMAKE_SOURCE_DIR}/test/mars_EM/korc_mars_EM.sh.in ${CMAKE_BINARY_DIR}/mars_EM_test/korc_mars_EM.sh)
configure_file(${CMAKE_SOURCE_DIR}/test/aorsa/korc_aorsa.sh.in ${CMAKE_BINARY_DIR}/aorsa_test/korc_aorsa.sh)
configure_file(${CMAKE_SOURCE_DIR}/test/cth/korc_cth.sh.in ${CMAKE_BINARY_DIR}/cth_test/korc_cth.sh)
configure_file(${CMAKE_SOURCE_DIR}/test/fio_m3dc1/korc_fio_m3dc1.sh.in ${CMAKE_BINARY_DIR}/fio_m3dc1_test/korc_fio_m3dc1.sh)
configure_file(${CMAKE_SOURCE_DIR}/test/fio_m3dc1_alpha/korc_fio_m3dc1_alpha.sh.in ${CMAKE_BINARY_DIR}/fio_m3dc1_alpha_test/korc_fio_m3dc1_alpha.sh)
configure_file(${CMAKE_SOURCE_DIR}/test/heat_orbits/korc_heat_orbits.sh.in ${CMAKE_BINARY_DIR}/heat_orbits_test/korc_heat_orbits.sh)
configure_file(${CMAKE_SOURCE_DIR}/test/fp_aval_flat_wall/korc_fp_aval_flat_wall.sh.in ${CMAKE_BINARY_DIR}/fp_aval_flat_wall_test/korc_fp_aval_flat_wall.sh)
configure_file(${CMAKE_SOURCE_DIR}/test/iter_sol_wall/korc_iter_sol_wall.sh.in ${CMAKE_BINARY_DIR}/iter_sol_wall_test/korc_iter_sol_wall.sh)
configure_file(${CMAKE_SOURCE_DIR}/test/iter_sol_wall_FO/korc_iter_sol_wall_FO.sh.in ${CMAKE_BINARY_DIR}/iter_sol_wall_FO_test/korc_iter_sol_wall_FO.sh)

file(MAKE_DIRECTORY ${CMAKE_BINARY_DIR}/bin/egyro_test)
file(MAKE_DIRECTORY ${CMAKE_BINARY_DIR}/bin/elong_trans_test)
file(MAKE_DIRECTORY ${CMAKE_BINARY_DIR}/bin/TGLF_DRR_test)
file(MAKE_DIRECTORY ${CMAKE_BINARY_DIR}/bin/mars_test)
#file(MAKE_DIRECTORY ${CMAKE_BINARY_DIR}/bin/mars_EM_test)
file(MAKE_DIRECTORY ${CMAKE_BINARY_DIR}/bin/aorsa_test)
file(MAKE_DIRECTORY ${CMAKE_BINARY_DIR}/bin/cth_test)
file(MAKE_DIRECTORY ${CMAKE_BINARY_DIR}/bin/fio_m3dc1_test)
file(MAKE_DIRECTORY ${CMAKE_BINARY_DIR}/bin/fio_m3dc1_alpha_test)
file(MAKE_DIRECTORY ${CMAKE_BINARY_DIR}/bin/heat_orbits_test)
file(MAKE_DIRECTORY ${CMAKE_BINARY_DIR}/bin/fp_aval_flat_wall_test)
file(MAKE_DIRECTORY ${CMAKE_BINARY_DIR}/bin/iter_sol_wall_test)
file(MAKE_DIRECTORY ${CMAKE_BINARY_DIR}/bin/iter_sol_wall_FO_test)
file(MAKE_DIRECTORY ${CMAKE_BINARY_DIR}/bin/unit_test)

foreach(RANK IN ITEMS 1 2 4)
  if(${RANK} LESS_EQUAL ${MPIEXEC_MAX_NUMPROCS})
    add_test (NAME egyro_test_${RANK}
	      COMMAND ${CMAKE_BINARY_DIR}/egyro_test/korc_egyro.sh ${RANK}
              WORKING_DIRECTORY ${CMAKE_BINARY_DIR}/bin)
    set_tests_properties (egyro_test_${RANK} PROPERTIES PROCESSORS ${RANK} ENVIRONMENT "${TEST_ENV}")

    add_test (NAME elong_trans_test_${RANK}
	      COMMAND ${CMAKE_BINARY_DIR}/elong_trans_test/korc_elong_trans.sh ${RANK}
              WORKING_DIRECTORY ${CMAKE_BINARY_DIR}/bin)
    set_tests_properties (elong_trans_test_${RANK} PROPERTIES PROCESSORS ${RANK} ENVIRONMENT "${TEST_ENV}")

    add_test (NAME TGLF_DRR_test_${RANK}
	      COMMAND ${CMAKE_BINARY_DIR}/TGLF_DRR_test/korc_TGLF_DRR.sh ${RANK}
              WORKING_DIRECTORY ${CMAKE_BINARY_DIR}/bin)
    set_tests_properties (TGLF_DRR_test_${RANK} PROPERTIES PROCESSORS ${RANK} ENVIRONMENT "${TEST_ENV}")

    add_test (NAME fp_aval_flat_wall_test_${RANK}
	      COMMAND ${CMAKE_BINARY_DIR}/fp_aval_flat_wall_test/korc_fp_aval_flat_wall.sh ${RANK}
              WORKING_DIRECTORY ${CMAKE_BINARY_DIR}/bin)
    set_tests_properties (fp_aval_flat_wall_test_${RANK} PROPERTIES PROCESSORS ${RANK} ENVIRONMENT "${TEST_ENV}")

    if(USE_PSPLINE)
      add_test (NAME mars_test_${RANK}
          COMMAND ${CMAKE_BINARY_DIR}/mars_test/korc_mars.sh ${RANK}
                WORKING_DIRECTORY ${CMAKE_BINARY_DIR}/bin)
      set_tests_properties (mars_test_${RANK} PROPERTIES PROCESSORS ${RANK} ENVIRONMENT "${TEST_ENV}")

      #add_test (NAME mars_EM_test_${RANK}
      #    COMMAND ${CMAKE_BINARY_DIR}/mars_EM_test/korc_mars_EM.sh ${RANK}
      #          WORKING_DIRECTORY ${CMAKE_BINARY_DIR}/bin)
      #set_tests_properties (mars_test_EM_${RANK} PROPERTIES PROCESSORS ${RANK} ENVIRONMENT "${TEST_ENV}")

      add_test (NAME aorsa_test_${RANK}
      COMMAND ${CMAKE_BINARY_DIR}/aorsa_test/korc_aorsa.sh ${RANK}
            WORKING_DIRECTORY ${CMAKE_BINARY_DIR}/bin)
      set_tests_properties (aorsa_test_${RANK} PROPERTIES PROCESSORS ${RANK} ENVIRONMENT "${TEST_ENV}")

      add_test (NAME cth_test_${RANK}
      COMMAND ${CMAKE_BINARY_DIR}/cth_test/korc_cth.sh ${RANK}
            WORKING_DIRECTORY ${CMAKE_BINARY_DIR}/bin)
      set_tests_properties (cth_test_${RANK} PROPERTIES PROCESSORS ${RANK} ENVIRONMENT "${TEST_ENV}")

      add_test (NAME iter_sol_wall_test_${RANK}
      COMMAND ${CMAKE_BINARY_DIR}/iter_sol_wall_test/korc_iter_sol_wall.sh ${RANK}
            WORKING_DIRECTORY ${CMAKE_BINARY_DIR}/bin)
      set_tests_properties (iter_sol_wall_test_${RANK} PROPERTIES PROCESSORS ${RANK} ENVIRONMENT "${TEST_ENV}")

      add_test (NAME iter_sol_wall_FO_test_${RANK}
      COMMAND ${CMAKE_BINARY_DIR}/iter_sol_wall_FO_test/korc_iter_sol_wall_FO.sh ${RANK}
            WORKING_DIRECTORY ${CMAKE_BINARY_DIR}/bin)
      set_tests_properties (iter_sol_wall_FO_test_${RANK} PROPERTIES PROCESSORS ${RANK} ENVIRONMENT "${TEST_ENV}")
    endif()

    if(USE_FIO)
      add_test (NAME fio_m3dc1_test_${RANK}
      COMMAND ${CMAKE_BINARY_DIR}/fio_m3dc1_test/korc_fio_m3dc1.sh ${RANK}
            WORKING_DIRECTORY ${CMAKE_BINARY_DIR}/bin)
      set_tests_properties (fio_m3dc1_test_${RANK} PROPERTIES PROCESSORS ${RANK} ENVIRONMENT "${TEST_ENV}")

      add_test (NAME fio_m3dc1_alpha_test_${RANK}
      COMMAND ${CMAKE_BINARY_DIR}/fio_m3dc1_alpha_test/korc_fio_m3dc1_alpha.sh ${RANK}
            WORKING_DIRECTORY ${CMAKE_BINARY_DIR}/bin)
      set_tests_properties (fio_m3dc1_alpha_test_${RANK} PROPERTIES PROCESSORS ${RANK} ENVIRONMENT "${TEST_ENV}")
      
      add_test (NAME heat_orbits_test_${RANK}
      COMMAND ${CMAKE_BINARY_DIR}/heat_orbits_test/korc_heat_orbits.sh ${RANK}
            WORKING_DIRECTORY ${CMAKE_BINARY_DIR}/bin)
      set_tests_properties (heat_orbits_test_${RANK} PROPERTIES PROCESSORS ${RANK} ENVIRONMENT "${TEST_ENV}")
    endif()

    #add_test (NAME unit_testing_${RANK}
    #          COMMAND ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} ${RANK} ./xtest unit_test/
    #          WORKING_DIRECTORY ${CMAKE_BINARY_DIR}/bin)
    #set_tests_properties (unit_testing_${RANK} PROPERTIES PROCESSORS ${RANK} ENVIRONMENT "${TEST_ENV}")
  endif()
endforeach()

