# ==============================================================================
# FFDevel CMake File
# ==============================================================================

# program objects --------------------------------------------------------------
SET(GENPOINTS_SRC
        genpoints.f90
        genpoints_dat.f90
        genpoints_control.f90
        genpoints_math.f90
        sobol.cpp
        )

# final build ------------------------------------------------------------------
ADD_EXECUTABLE(genpoints ${GENPOINTS_SRC})
SET_TARGET_PROPERTIES(genpoints PROPERTIES LINKER_LANGUAGE Fortran)
ADD_DEPENDENCIES(genpoints ffdevel_shared)

TARGET_LINK_LIBRARIES(genpoints
        ffdevel
        ${PRMFILE_FLIB_NAME}
        ${SCIMAFIC_FLIB_NAME}
        ${LAPACK_LIB_NAME}
        ${BLAS_LIB_NAME}
        )

INSTALL(TARGETS
            genpoints
        DESTINATION
            bin
        )
