# ==============================================================================
# FFDevel CMake File
# ==============================================================================

# program objects --------------------------------------------------------------
SET(SIAPOINTS_SRC
        siapoints_dat.f90
        siapoints_control.f90
        siapoints.f90
        )

# final build ------------------------------------------------------------------
ADD_EXECUTABLE(siapoints ${SIAPOINTS_SRC})
ADD_DEPENDENCIES(siapoints ffdevel_shared)

TARGET_LINK_LIBRARIES(siapoints
        ffdevel
        ${PRMFILE_FLIB_NAME}
        ${SCIMAFIC_FLIB_NAME}
        ${LAPACK_LIB_NAME}
        ${BLAS_LIB_NAME}
        )

INSTALL(TARGETS
            siapoints
        DESTINATION
            bin
        )
