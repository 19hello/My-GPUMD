if(PKG_USER-GPUMD-NEP)
  option(GPUMD_NEP_GPU "Build CUDA backend for pair_style nep/gpumd/gpu" OFF)

  set(USER-GPUMD-NEP_SOURCES
    ${LAMMPS_SOURCE_DIR}/USER-GPUMD-NEP/pair_nep_gpumd.cpp
    ${LAMMPS_SOURCE_DIR}/USER-GPUMD-NEP/nep_gpumd.cpp
    ${LAMMPS_SOURCE_DIR}/USER-GPUMD-NEP/pair_nep_gpumd_gpu.cpp
  )

  set(USER-GPUMD-NEP_HEADERS
    ${LAMMPS_SOURCE_DIR}/USER-GPUMD-NEP/pair_nep_gpumd.h
    ${LAMMPS_SOURCE_DIR}/USER-GPUMD-NEP/nep_gpumd.h
    ${LAMMPS_SOURCE_DIR}/USER-GPUMD-NEP/dftd3para.h
    ${LAMMPS_SOURCE_DIR}/USER-GPUMD-NEP/pair_nep_gpumd_gpu.h
    ${LAMMPS_SOURCE_DIR}/USER-GPUMD-NEP/nep_gpumd_gpu_backend.h
  )

  if(GPUMD_NEP_GPU)
    enable_language(CUDA)
    find_package(CUDAToolkit REQUIRED)
    list(APPEND USER-GPUMD-NEP_SOURCES
      ${LAMMPS_SOURCE_DIR}/USER-GPUMD-NEP/nep_gpumd_gpu.cu
    )
    list(APPEND USER-GPUMD-NEP_HEADERS
      ${LAMMPS_SOURCE_DIR}/USER-GPUMD-NEP/utilities/nep_utilities.cuh
    )
    target_compile_definitions(lammps PRIVATE LAMMPS_GPUMD_NEP_GPU)
    target_link_libraries(lammps PRIVATE CUDA::cudart)
  endif()

  get_property(LAMMPS_HEADERS GLOBAL PROPERTY HEADERS)
  list(APPEND LAMMPS_HEADERS ${USER-GPUMD-NEP_HEADERS})
  set_property(GLOBAL PROPERTY HEADERS "${LAMMPS_HEADERS}")

  get_target_property(LAMMPS_SOURCES lammps SOURCES)
  list(APPEND LAMMPS_SOURCES ${USER-GPUMD-NEP_SOURCES})
  set_property(TARGET lammps PROPERTY SOURCES "${LAMMPS_SOURCES}")
endif()
