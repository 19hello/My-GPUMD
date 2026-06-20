if(PKG_USER-NEP-GPU)
  option(NEP_GPU_CUDA "Build CUDA backend for pair_style nep/gpu" OFF)

  set(USER-NEP-GPU_SOURCES
    ${LAMMPS_SOURCE_DIR}/USER-NEP-GPU/pair_nep_gpu.cpp
    ${LAMMPS_SOURCE_DIR}/USER-NEP-GPU/nep_gpu.cpp
  )

  set(USER-NEP-GPU_HEADERS
    ${LAMMPS_SOURCE_DIR}/USER-NEP-GPU/pair_nep_gpu.h
    ${LAMMPS_SOURCE_DIR}/USER-NEP-GPU/nep_gpu.h
    ${LAMMPS_SOURCE_DIR}/USER-NEP-GPU/dftd3para.h
    ${LAMMPS_SOURCE_DIR}/USER-NEP-GPU/nep_gpu_backend.h
  )

  if(NEP_GPU_CUDA)
    enable_language(CUDA)
    find_package(CUDAToolkit REQUIRED)
    list(APPEND USER-NEP-GPU_SOURCES
      ${LAMMPS_SOURCE_DIR}/USER-NEP-GPU/nep_gpu_backend.cu
    )
    list(APPEND USER-NEP-GPU_HEADERS
      ${LAMMPS_SOURCE_DIR}/USER-NEP-GPU/utilities/nep_utilities.cuh
    )
    target_compile_definitions(lammps PRIVATE LAMMPS_NEP_GPU_CUDA)
    target_link_libraries(lammps PRIVATE CUDA::cudart)
  endif()

  get_property(LAMMPS_HEADERS GLOBAL PROPERTY HEADERS)
  list(APPEND LAMMPS_HEADERS ${USER-NEP-GPU_HEADERS})
  set_property(GLOBAL PROPERTY HEADERS "${LAMMPS_HEADERS}")

  get_target_property(LAMMPS_SOURCES lammps SOURCES)
  list(APPEND LAMMPS_SOURCES ${USER-NEP-GPU_SOURCES})
  set_property(TARGET lammps PROPERTY SOURCES "${LAMMPS_SOURCES}")
endif()
