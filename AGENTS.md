# FFDevel code formatting

Use the conventions in `src/lib/ffdevel` for new code. When editing existing
files, follow the surrounding style where conventions vary. Preserve license
headers and keep formatting changes local to the code you touch.

## Free-form Fortran (.f90 and .F90)

- Use four spaces per indentation level and avoid tabs. Keep lines within
  132 columns. Wrap long expressions with a trailing `&` and align continued
  terms or arguments with the first line.
- Start module statements, module-level declarations, `contains`, and procedure
  headers at column one. Indent procedure bodies, derived type components,
  and nested blocks by one level each. Align closing statements with their
  opening statements. Include the procedure name in `end subroutine` and
  `end function`.
- Use lowercase keywords and lowercase names with underscores for most
  variables and procedures. Follow the local `ffdev_` prefix for library
  modules and procedures. Preserve uppercase names for types and constants
  such as `GEOMETRY`, `DEVDP`, and `DEV_ERR`.
- Introduce each procedure with its name between two lines of `! ===...`
  matching the file's existing banners. Use brief `! ` comments and blank
  lines to separate logical steps.
- Group `use` statements before `implicit none`. Declare arguments first,
  then locals. Separate these groups with a short dashed comment and put
  a longer dashed comment before executable statements.
- Align `::`, names, and trailing comments within each declaration group.
  Keep attributes and array bounds compact, as in `real(DEVDP),allocatable`
  and `rows(:,:)`. Preserve older declaration layouts in existing routines.
- Space assignments as in `energy = 0.0d0`. Keep calls, subscripts, and
  component access compact, as in `call ffdev_energy_bonds(top,geo)`.
- Follow the common forms `if( i .gt. 0 ) then`, `do i=1,n`, `end if`, and
  `end do`. Keep local variants such as `endif` consistent within a routine.

### Procedure example

```fortran
! ==============================================================================
! subroutine ffdev_example_sum
! ==============================================================================

subroutine ffdev_example_sum(values,total)

    use ffdev_sizes

    implicit none
    real(DEVDP)     :: values(:)
    real(DEVDP)     :: total
    ! -------------------------------------------
    integer         :: i
    ! --------------------------------------------------------------------------

    total = 0.0d0
    do i=1,size(values)
        total = total + values(i)
    end do

end subroutine ffdev_example_sum
```

## C++ optimizer wrappers

Follow `src/lib/ffdevel/optimizers/shark-ml1.cpp`. Use four-space indentation,
put function opening braces on their own lines, and keep control block opening
braces on the control statement line. Separate functions with the existing
dashed `//` comment lines.

## Regression tests

Keep regression tests under `share/ffdevel/tests/02.regressions/`, grouped
by program. The `siapoints` regression tests are in
`share/ffdevel/tests/02.regressions/siapoints/`.

- `siapoints.py` tests point selection and output formats.
- `sia_geometry.f90` tests the geometry calculations used in SIA.
