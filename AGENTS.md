# FFDevel code formatting and development guidelines

## General conventions

- Follow the conventions established in the `src` directory when writing new code.
- When modifying existing files, follow the surrounding coding style where conventions vary.
- Preserve existing license headers.
- Keep formatting changes local to the code being modified. Avoid unrelated reformatting.

## Code readability and documentation

- All generated Fortran and C++ source code must be easily readable, understandable, and maintainable by humans.
- Prefer clear and straightforward implementations over unnecessarily complex or excessively compact code.
- Use descriptive names for variables, procedures, functions, and classes.
- Document the purpose and functionality of every procedure and function in its header, including the meaning of its arguments and return value, where applicable.
- Divide longer procedures and functions into logical blocks, each introduced by a brief comment summarizing its purpose.
- Use comments to explain non-obvious algorithms, mathematical expressions, assumptions, and implementation decisions rather than merely restating the code.
- Keep documentation and comments consistent with the implementation.

## Physical units

FFDevel uses a consistent system of physical units for all internal calculations, data structures, and numerical algorithms.

### Internal units

- **Energy:** kcal/mol
- **Distance:** Å (angstrom)
- **Angle:** rad (radian)

All internal calculations must use these units consistently. Derived physical quantities must be expressed in units consistent with the corresponding internal base units.

### User-facing units

- Use degrees instead of radians for angular quantities provided through user interfaces, including control files, command-line arguments, and interactive input.
- Report angular quantities, such as bond angles, dihedral angles, equilibrium angles, and angular deviations, in degrees in human-readable output.
- Perform conversions between degrees and radians at the interface between user-facing and internal representations.
- Avoid unnecessary unit conversions within numerical algorithms and internal procedures.
- Do not print unit names with the values in both input parsing or output. 

### Derived quantities

All derived quantities must remain in internal units, including when printed or provided through user interfaces. This applies particularly to:

| Quantity | Unit |
|---|---|
| Cartesian energy gradient | kcal/mol/Å |
| Angular energy gradient | kcal/mol/rad |
| Cartesian Hessian element | kcal/mol/Å² |
| Angular Hessian element | kcal/mol/rad² |
| Mixed distance–angle Hessian element | kcal/mol/Å/rad |
| Bond force constant | kcal/mol/Å² |
| Angle force constant | kcal/mol/rad² |
| Harmonic dihedral force constant | kcal/mol/rad² |
| Fourier torsional amplitude | kcal/mol |

Do not rescale derived quantities involving angular derivatives to degree-based units, even when the corresponding angles are reported in degrees.

### Implementation and documentation

- Use established FFDevel conversion constants or utility procedures for unit conversions.
- Avoid hard-coded numerical conversion factors.
- Clearly document the expected physical units of procedure arguments, return values, and data structure components where applicable.
- Explicitly indicate physical units in output table headers, diagnostic messages, and user documentation wherever practical.
- Ensure that newly implemented energy terms, gradients, Hessians, restraints, constraints, and optimization algorithms follow the internal unit conventions.
- Preserve dimensional consistency throughout mathematical expressions and numerical calculations.

## Free-form Fortran (`.f90` and `.F90`)

### Indentation and layout

- Use four spaces per indentation level. Do not use tabs.
- Keep lines within 132 columns.
- Wrap long expressions and argument lists using a trailing `&`. Align continuation lines with the corresponding terms or arguments on the first line.
- Start module statements, module-level declarations, `contains` statements, and procedure headers at column one.
- Indent procedure bodies, derived type components, and nested blocks by one level each.
- Align closing statements with their corresponding opening statements.
- Always include the procedure name in `end subroutine` and `end function` statements.

### Naming conventions

- Use lowercase Fortran keywords.
- Use lowercase names with underscores for most variables, procedures, and functions.
- Follow the established `ffdev_` prefix convention for library modules.
- Prefix the names of public procedures and functions with the full name of their parent module.
- Private or internal procedures and functions do not necessarily need to follow the module-prefix convention.
- Preserve uppercase names for derived types and constants, such as `GEOMETRY`, `DEVDP`, and `DEV_ERR`.

### Declarations

- Declare all variables explicitly.
- Require `implicit none`, either at the module level or locally within standalone procedures and functions.
- Place `use` statements before `implicit none`.
- Declare dummy arguments first, followed by local variables.
- Separate argument declarations from local variable declarations using a short dashed comment line.
- Separate declarations from executable statements using a longer dashed comment line.
- Explicitly specify the intent of all dummy arguments in newly written procedures and functions using `intent(in)`, `intent(out)`, or `intent(inout)`, as appropriate.
- Align `::`, variable names, and trailing comments within each declaration group.
- Keep declaration attributes and array bounds compact, as in `real(DEVDP),allocatable` and `rows(:,:)`.
- Preserve existing declaration layouts when modifying older routines unless a change is necessary for readability or correctness.

### Procedures and documentation

- Introduce each procedure or function with a documentation header enclosed between two `! ===...` comment lines, matching the existing banners in the file.
- Include the procedure or function name and a concise description of its functionality in the header.
- Document the meaning of its arguments and, for functions, the returned value.
- Use brief `! ` comments and blank lines to separate logical steps within procedure bodies.
- Provide additional documentation for complex algorithms and numerical methods where necessary.

### Expressions and control statements

- Use spaces around assignment operators, as in `energy = 0.0d0`.
- Keep procedure calls, array subscripts, and derived type component access compact, as in `call ffdev_energy_bonds(top,geo)`.
- Follow the established formatting of control statements:
  - `if( i .gt. 0 ) then`
  - `do i=1,n`
  - `end if`
  - `end do`
- Preserve local variants, such as `endif`, when modifying existing routines. Maintain consistency within each routine.

### Procedure example

```fortran
module ffdev_math
contains

! ==============================================================================
! subroutine ffdev_math_example_sum
!
! Calculate the sum of all elements in an array.
!
! values - input array of real values
! total  - calculated sum of the array elements
! ==============================================================================

subroutine ffdev_math_example_sum(values,total)

    use ffdev_sizes

    implicit none
    real(DEVDP),intent(in)  :: values(:)
    real(DEVDP),intent(out) :: total
    ! -------------------------------------------
    integer                 :: i
    ! --------------------------------------------------------------------------

    ! Initialize the accumulator.
    total = 0.0d0

    ! Accumulate individual array elements.
    do i=1,size(values)
        total = total + values(i)
    end do

end subroutine ffdev_math_example_sum

! ------------------------------------------------------------------------------
end module ffdev_math
```

## C++ optimizer wrappers

Follow the coding conventions established in `src/lib/ffdevel/optimizers/shark-ml1.cpp`.

- Use four spaces per indentation level. Do not use tabs.
- Place function opening braces on their own lines.
- Place control-block opening braces on the same line as the corresponding control statement.
- Separate functions using the established dashed `//` comment lines.
- Document the purpose, arguments, and return values of functions.
- Use brief comments to identify logical blocks within longer functions.
- Maintain consistency with the existing optimizer wrappers.

## Regression tests

- Store regression tests under `share/ffdevel/tests/02.regressions/`.
- Organize regression tests into subdirectories according to the program being tested.
- Follow the structure and conventions of existing regression tests.
- Add or update relevant regression tests when introducing new functionality or fixing bugs.
- Ensure that regression tests are reproducible and that their expected results are clearly defined.
- Do not modify reference results merely to make a failing regression test pass. Changes to reference results must be justified by intentional changes in program behavior.

For example, regression tests for the `siapoints` program are located in `share/ffdevel/tests/02.regressions/siapoints/`.