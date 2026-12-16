@page gpuParallelization GPU Parallelization

MFC compiles GPU code via OpenACC and in the future OpenMP as well.

To swap between OpenACC and OpenMP, MFC uses custom GPU macros that translate to equivalent OpenACC and OpenMP directives.
FYPP is used to process the GPU macros.

[OpenACC Quick start Guide](https://openacc-best-practices-guide.readthedocs.io/en/latest/01-Introduction.html)

[OpenACC API Documentation](https://www.openacc.org/sites/default/files/inline-files/API%20Guide%202.7.pdf)

------------------------------------------------------------------------------------------

## Macro API Documentation

Note: Use key-value pairing when using macros, since ordering is not guaranteed or stable.

### Data Type Meanings

- Integer is a number

- Boolean is a pythonic boolean whose valid options are `True` or `False`.

- String List is given as a comma separated list surrounded by brackets and inside quotations
  - Ex: ``'[hello, world, Fortran]'``

- 2-level string list is given as a comma separated list of string lists surrounded by brackets and inside quotations
  - Ex: ``'[[hello, world], [Fortran, MFC]]'`` or ``'[[hello]]'``

### Data Flow

- Data on the GPU has a reference counter
- When data is referred to as being allocated, GPU memory is allocated if the data is not already present in GPU memory. For a variable that is already present, only the reference counter is incremented.
- When data is referred to as being deallocated, the reference counter is decremented, and the data is actually deallocated from GPU memory if the counter is zero.
- When data is referred to as being attached, the device pointer attaches to the target if it is not already attached. If the pointer is already attached, only the attachment counter is incremented.
- When data is referred to as being detached, the attachment counter is decremented, and the data is actually detached if the counter is zero.

------------------------------------------------------------------------------------------

### Computation Macros

<details>
  <summary><code>GPU_PARALLEL_LOOP</code>: Execute the following loop on the GPU in parallel</summary>

**Macro Invocation**

To parallelize a loop, place the two macro calls on either end of the loop:

```C
$:GPU_PARALLEL_LOOP(...)
   {code}
$:END_GPU_PARALLEL_LOOP()
```

The macros wrap the lines in `code` with parallelization calls to openACC or openMP, depending on environment
and compiler settings.

**Parameters**

| name             | data type           | Default Value     | description                                                                               |
|------------------|---------------------|-------------------|-------------------------------------------------------------------------------------------|
| `code`           | code                | Required          | Region of code where the GPU parallelizes loops                                           |
| `collapse`       | integer             | None              | Number of loops to combine into 1 loop                                                    |
| `parallelism`    | string list         | '\[gang,vector\]' | Parallelism granularity to use for this loop                                              |
| `default`        | string              | 'present'         | Implicit assumptions compiler should make                                                 |
| `private`        | string list         | None              | Variables that are private to each iteration/thread                                       |
| `privateArrays`  | string list         | None              | Local arrays private to each iteration; on OpenMP they are mapped `alloc` so they are not copied each launch |
| `firstprivate`   | string list         | None              | Initialized variables that are private to each iteration/thread                           |
| `reduction`      | 2-level string list | None              | Variables unique to each iteration and reduced at the end                                 |
| `reductionOp`    | string list         | None              | Operator that each list of reduction will reduce with                                     |
| `copy`           | string list         | None              | Allocates and copies data to GPU on entrance, then deallocated and copies to CPU on exit  |
| `copyin`         | string list         | None              | Allocates and copies data to GPU on entrance and then deallocated on exit                 |
| `copyinReadOnly` | string list         | None              | Allocates and copies readonly data to GPU and then deallocated on exit                    |
| `copyout`        | string list         | None              | Allocates data on GPU on entrance and then deallocates and copies to CPU on exit          |
| `create`         | string list         | None              | Allocates data on GPU on entrance and then deallocates on exit                            |
| `no_create`      | string list         | None              | Use data in CPU memory unless data is already in GPU memory (OpenACC only)                |
| `present`        | string list         | None              | Data that must be present in GPU memory. Increment counter on entrance, decrement on exit |
| `deviceptr`      | string list         | None              | Pointer variables that are already allocated on GPU memory                                |
| `attach`         | string list         | None              | Attaches device pointer to device targets on entrance, then detach on exit                |
| `extraAccArgs`   | string              | None              | String of any extra arguments added to the OpenACC directive                              |
| `extraOmpArgs`   | string              | None              | String of any extra arguments added to the OpenMP directive                               |

**Parameter Restrictions**

| name          | Restricted range                                  |
|---------------|---------------------------------------------------|
| `collapse`    | Must be greater than 1                            |
| `parallelism` | Valid elements: 'gang', 'worker', 'vector', 'seq' |
| `default`     | 'present' or 'none'                               |

**Additional information**

- default present means that any non-scalar data is assumed to be present on the GPU
- default none means that the compiler should not implicitly determine the data attributes for any variable
- reduction and reductionOp must match in length
- With ``reduction='[[sum1, sum2], [largest]]'`` and ``reductionOp='[+, max]'``, `sum1` and `sum2` will be the sum of sum1/sum2 in each loop iteration, and `largest` will be the maximum value of `largest` over all the loop iterations.
- A variable does not need to be added for both, since a reduction implies a copy.

**Example**

```C
  #:call GPU_PARALLEL_LOOP(collapse=3, private='[tmp, r]', reduction='[[vol, avg], [max_val]]', reductionOp='[+, MAX]')
    {code}
    ...
  #:endcall GPU_PARALLEL_LOOP
  #:call GPU_PARALLEL_LOOP(collapse=2, private='[sum_holder]', copyin='[starting_sum]', copyout='[eigenval,C]')
     {code}
    ...
  #:endcall GPU_PARALLEL_LOOP
```

</details>

<details>
  <summary><code>GPU_LOOP</code>: Execute loop on GPU</summary>

**Macro Invocation**

Uses FYPP eval directive using `$:`

`$:GPU_LOOP(...)`

**Parameters**

| name              | data type           | Default Value | description                                                                                      |
|-------------------|---------------------|---------------|--------------------------------------------------------------------------------------------------|
| `collapse`        | integer             | None          | Number of loops to combine into 1 loop                                                           |
| `parallelism`     | string list         | None          | Parallelism granularity to use for this loop                                                     |
| `data_dependency` | string              | None          | 'independent'-> assert loop iterations are independent, 'auto->let compiler analyze dependencies |
| `private`         | string list         | None          | Variables that are private to each iteration/thread                                              |
| `reduction`       | 2-level string list | None          | Variables unique to each iteration and reduced at the end                                        |
| `reductionOp`     | string list         | None          | Operator that each list of reduction will reduce with                                            |
| `extraAccArgs`    | string              | None          | String of any extra arguments added to the OpenACC directive                                     |
| `extraOmpArgs`    | string              | None          | String of any extra arguments added to the OpenMP directive                                      |

**Parameter Restrictions**

| name              | Restricted range                                  |
|-------------------|---------------------------------------------------|
| `collapse`        | Must be greater than 1                            |
| `parallelism`     | Valid elements: 'gang', 'worker', 'vector', 'seq' |
| `data_dependency` | 'auto' or 'independent'                           |

**Additional information**

- Loop parallelism is most commonly ``'[seq]'``
- reduction and reductionOp must match in length
- With ``reduction='[[sum1, sum2], [largest]]'`` and ``reductionOp='[+, max]'``, `sum1` and `sum2` will be the sum of sum1/sum2 in each loop iteration, and `largest` will be the maximum value of `largest` over all the loop iterations.

**Example**

```python
 $:GPU_LOOP(parallelism='[seq]')
 $:GPU_LOOP(collapse=3, parallelism='[seq]',private='[tmp, r]')
```

</details>

<details>
  <summary><code>GPU_PARALLEL</code>: Execute the following on the GPU in parallel</summary>

**Macro Invocation**

Uses FYPP call directive using `#:call`

```C
#:call GPU_PARALLEL(...)
   {code}
#:endcall GPU_PARALLEL 
```

**Parameters**

| name             | data type           | Default Value | description                                                                               |
|------------------|---------------------|---------------|-------------------------------------------------------------------------------------------|
| `code`           | code                | Required      | Region of code where a kernel is launched on the GPU                                      |
| `default`        | string              | 'present'     | Implicit assumptions compiler should make                                                 |
| `private`        | string list         | None          | Variables that are private to each iteration/thread                                       |
| `firstprivate`   | string list         | None          | Initialized variables that are private to each iteration/thread                           |
| `reduction`      | 2-level string list | None          | Variables unique to each iteration and reduced at the end                                 |
| `reductionOp`    | string list         | None          | Operator that each list of reduction will reduce with                                     |
| `copy`           | string list         | None          | Allocates and copies data to GPU on entrance, then deallocated and copies to CPU on exit  |
| `copyin`         | string list         | None          | Allocates and copies data to GPU on entrance and then deallocated on exit                 |
| `copyinReadOnly` | string list         | None          | Allocates and copies readonly data to GPU and then deallocated on exit                    |
| `copyout`        | string list         | None          | Allocates data on GPU on entrance and then deallocates and copies to CPU on exit          |
| `create`         | string list         | None          | Allocates data on GPU on entrance and then deallocates on exit                            |
| `no_create`      | string list         | None          | Use data in CPU memory unless data is already in GPU memory (OpenACC only)                |
| `present`        | string list         | None          | Data that must be present in GPU memory. Increment counter on entrance, decrement on exit |
| `deviceptr`      | string list         | None          | Pointer variables that are already allocated on GPU memory                                |
| `attach`         | string list         | None          | Attaches device pointer to device targets on entrance, then detach on exit                |
| `extraAccArgs`   | string              | None          | String of any extra arguments added to the OpenACC directive                              |
| `extraOmpArgs`   | string              | None          | String of any extra arguments added to the OpenMP directive                               |

**Parameter Restrictions**

| name          | Restricted range                                  |
|---------------|---------------------------------------------------|
| `default`     | 'present' or 'none'                               |

**Additional information**

- default present means that any non-scalar data is assumed to be present on the GPU
- default none means that the compiler should not implicitly determine the data attributes for any variable
- reduction and reductionOp must match in length
- With ``reduction='[[sum1, sum2], [largest]]'`` and ``reductionOp='[+, max]'``, `sum1` and `sum2` will be the sum of sum1/sum2 in each loop iteration, and `largest` will be the maximum value of `largest` over all the loop iterations.
- A variable does not need to be added for both, since a reduction implies a copy.

**Example**

```C
 #:call GPU_PARALLEL()
      {code}
      ...
 #:endcall GPU_PARALLEL
 #:call GPU_PARALLEL(create='[pixel_arr]', copyin='[initial_index]')
      {code}
      ...
 #:endcall
```

</details>

------------------------------------------------------------------------------------------

### Data Control Macros

<details>
 <summary><code>GPU_DATA</code>: Make data accessible on GPU in specified region</summary>

**Macro Invocation**

Uses FYPP call directive using `#:call`

```C
#:call GPU_DATA(...)
   {code}
#:endcall GPU_DATA 
```

**Parameters**

| name             | data type   | Default Value | description                                                                                  |
|------------------|-------------|---------------|----------------------------------------------------------------------------------------------|
| `code`           | code        | Required      | Region of code where defined data is accessible                                              |
| `copy`           | string list | None          | Allocates and copies variable to GPU on entrance, then deallocated and copies to CPU on exit |
| `copyin`         | string list | None          | Allocates and copies data to GPU on entrance and then deallocated on exit                    |
| `copyinReadOnly` | string list | None          | Allocates and copies a readonly variable to GPU and then deallocated on exit                 |
| `copyout`        | string list | None          | Allocates data on GPU on entrance and then deallocates and copies to CPU on exit             |
| `create`         | string list | None          | Allocates data on GPU on entrance and then deallocates on exit                               |
| `no_create`      | string list | None          | Use data in CPU memory unless data is already in GPU memory (OpenACC only)                   |
| `present`        | string list | None          | Data that must be present in GPU memory. Increment counter on entrance, decrement on exit    |
| `deviceptr`      | string list | None          | Pointer variables that are already allocated on GPU memory                                   |
| `attach`         | string list | None          | Attaches device pointer to device targets on entrance, then detach on exit                   |
| `default`        | string      | None          | Implicit assumptions compiler should make                                                    |
| `extraAccArgs`   | string      | None          | String of any extra arguments added to the OpenACC directive                                 |
| `extraOmpArgs`   | string      | None          | String of any extra arguments added to the OpenMP directive                                  |


**Parameter Restrictions**

| name   | Restricted range                                 |
|--------|--------------------------------------------------|
| `code` | Do not assign it manually with key-value pairing |

**Example**

```C
 #:call GPU_DATA(copy='[pixel_arr]', copyin='[starting_pixels, initial_index]',attach='[p_real, p_cmplx, p_fltr_cmplx]')
      {code}
      ...
 #:endcall GPU_DATA
 #:call GPU_DATA(create='[pixel_arr]', copyin='[initial_index]')
      {code}
      ...
 #:endcall
```

</details>

<details>
 <summary><code>GPU_ENTER_DATA</code>: Allocate/move data to GPU until matching GPU_EXIT_DATA or program termination</summary>

**Macro Invocation**

Uses FYPP eval directive using `$:`

`$:GPU_ENTER_DATA(...)`

**Parameter**

| name             | data type   | Default Value | description                                                  |
|------------------|-------------|---------------|--------------------------------------------------------------|
| `copyin`         | string list | None          | Allocates and copies data to GPU on entrance                 |
| `copyinReadOnly` | string list | None          | Allocates and copies a readonly variable to GPU on entrance  |
| `create`         | string list | None          | Allocates data on GPU on entrance                            |
| `attach`         | string list | None          | Attaches device pointer to device targets on entrance        |
| `extraAccArgs`   | string      | None          | String of any extra arguments added to the OpenACC directive |
| `extraOmpArgs`   | string      | None          | String of any extra arguments added to the OpenMP directive  |


**Example**

```python
 $:GPU_ENTER_DATA(copyin='[pixels_arr]', copyinReadOnly='[starting_pixels, initial_index]')
 $:GPU_ENTER_DATA(create='[bc_buffers(1:num_dims, -1:1)]', copyin='[initial_index]')
```

</details>

<details>
 <summary><code>GPU_EXIT_DATA</code>: Deallocate/move data from GPU created by GPU_ENTER_DATA</summary>

**Macro Invocation**

Uses FYPP eval directive using `$:`

`$:GPU_EXIT_DATA(...)`

**Parameters**

| name           | data type   | Default Value | description                                                  |
|----------------|-------------|---------------|--------------------------------------------------------------|
| `copyout`      | string list | None          | Deallocates and copies data from GPU to CPU on exit          |
| `delete`       | string list | None          | Deallocates data on GPU on exit                              |
| `detach`       | string list | None          | Detach device pointer from device targets on exit            |
| `extraAccArgs` | string      | None          | String of any extra arguments added to the OpenACC directive |
| `extraOmpArgs` | string      | None          | String of any extra arguments added to the OpenMP directive  |


**Example**

```python
 $:GPU_EXIT_DATA(copyout='[pixels_arr]', delete='[starting_pixels, initial_index]')
 $:GPU_EXIT_DATA(delete='[bc_buffers(1:num_dims, -1:1)]', copyout='[initial_index]')
```

</details>

<details>
 <summary><code>GPU_DECLARE</code>: Allocate module variables on GPU or for implicit data region </summary>

**Macro Invocation**

Uses FYPP eval directive using `$:`

`$:GPU_DECLARE(...)`

**Parameters**

| name             | data type   | Default Value | description                                                                               |
|------------------|-------------|---------------|-------------------------------------------------------------------------------------------|
| `copy`           | string list | None          | Allocates and copies data to GPU on entrance, then deallocated and copies to CPU on exit  |
| `copyin`         | string list | None          | Allocates and copies data to GPU on entrance and then deallocated on exit                 |
| `copyinReadOnly` | string list | None          | Allocates and copies a readonly variable to GPU and then deallocated on exit              |
| `copyout`        | string list | None          | Allocates data on GPU on entrance and then deallocates and copies to CPU on exit          |
| `create`         | string list | None          | Allocates data on GPU on entrance and then deallocates on exit                            |
| `present`        | string list | None          | Data that must be present in GPU memory. Increment counter on entrance, decrement on exit |
| `deviceptr`      | string list | None          | Pointer variables that are already allocated on GPU memory                                |
| `link`           | string list | None          | Declare global link, and only allocate when variable used in data clause.                 |
| `extraAccArgs`   | string      | None          | String of any extra arguments added to the OpenACC directive                              |
| `extraOmpArgs`   | string      | None          | String of any extra arguments added to the OpenMP directive                               |


**Additional information**

- An implicit data region is created at the start of each procedure and ends after the last executable statement in that procedure.
- Use only create, copyin, device_resident or link clauses for module variables
- GPU_DECLARE exit is the end of the implicit data region
- Link is useful for large global static data objects

**Example**

```python
 $:GPU_DECLARE(create='[x_cb,y_cb,z_cb,x_cc,y_cc,z_cc,dx,dy,dz,dt,m,n,p]')
 $:GPU_DECLARE(create='[x_cb,y_cb,z_cb]', copyin='[x_cc,y_cc,z_cc]', link='[dx,dy,dz,dt,m,n,p]')
```

</details>

<details>
 <summary><code>GPU_UPDATE</code>: Updates data from CPU to GPU or GPU to CPU</summary>

**Macro Invocation**

Uses FYPP eval directive using `$:`

`$:GPU_UPDATE(...)`

**Parameters**

| name           | data type   | Default Value | description                                                  |
|----------------|-------------|---------------|--------------------------------------------------------------|
| `host`         | string list | None          | Updates data from GPU to CPU                                 |
| `device`       | string list | None          | Updates data from CPU to GPU                                 |
| `extraAccArgs` | string      | None          | String of any extra arguments added to the OpenACC directive |
| `extraOmpArgs` | string      | None          | String of any extra arguments added to the OpenMP directive  |


**Example**

```python
 $:GPU_UPDATE(host='[arr1, arr2]')
 $:GPU_UPDATE(host='[updated_gpu_val]', device='[updated_cpu_val]')
```

</details>

<details>
 <summary><code>GPU_HOST_DATA</code>: Make GPU memory address available on CPU</summary>

**Macro Invocation**

Uses FYPP call directive using `#:call`

```C
 #:call GPU_HOST_DATA(...)
    {code}
 #:endcall GPU_HOST_DATA 
```

**Parameters**

| name              | data type   | Default Value | description                                                      |
|-------------------|-------------|---------------|------------------------------------------------------------------|
| `code`            | code        | Required      | Region of code where GPU memory addresses is accessible          |
| `use_device_addr` | string list | None          | Use GPU memory address of variable instead of CPU memory address |
| `use_device_ptr`  | string list | None          | Use GPU pointer of pointers instead of CPU pointer               |
| `extraAccArgs`    | string      | None          | String of any extra arguments added to the OpenACC directive     |
| `extraOmpArgs`    | string      | None          | String of any extra arguments added to the OpenMP directive      |


**Parameter Restrictions**

| name   | Restricted range                                 |
|--------|--------------------------------------------------|
| `code` | Do not assign it manually with key-value pairing |

**Example**

```C
 #:call GPU_HOST_DATA(use_device='[addr1, addr2]')
      {code}
      ...
 #:endcall GPU_HOST_DATA
 #:call GPU_HOST_DATA(use_device='[display_arr]')
      {code}
      ...
  #:endcall
```

</details>

------------------------------------------------------------------------------------------

### Synchronization Macros

<details>
 <summary><code>GPU_WAIT</code>: Makes CPU wait for async GPU activities</summary>

**Macro Invocation**

Uses FYPP eval directive using `$:`

`$:GPU_WAIT(...)`

**Parameters**

| name           | data type | Default Value | description                                                  |
|----------------|-----------|---------------|--------------------------------------------------------------|
| `extraAccArgs` | string    | None          | String of any extra arguments added to the OpenACC directive |
| `extraOmpArgs` | string    | None          | String of any extra arguments added to the OpenMP directive  |


**Example**

```python
 $:GPU_WAIT()
```

</details>

<details>
 <summary><code>GPU_ATOMIC</code>: Do an atomic operation on the GPU</summary>

**Macro Invocation**

Uses FYPP eval directive using `$:`

`$:GPU_ATOMIC(...)`

**Parameters**

| name           | data type | Default Value | description                                                  |
|----------------|-----------|---------------|--------------------------------------------------------------|
| `atomic`       | string    | Required      | Which atomic operation is performed                          |
| `extraAccArgs` | string    | None          | String of any extra arguments added to the OpenACC directive |
| `extraOmpArgs` | string    | None          | String of any extra arguments added to the OpenMP directive  |


**Parameter Restrictions**

| name     | Restricted range                        |
|----------|-----------------------------------------|
| `atomic` | 'read', 'write', 'update', or 'capture' |

**Additional information**

- read atomic is reading in a value
  - Ex: `v=x`
- write atomic is writing a value to a variable
  - Ex:`x=square(tmp)`
- update atomic is updating a variable in-place
  - Ex:`x= x .and. 1`
- Capture is a pair of read/write/update operations with one dependent on the other
  - Ex:

  ```Fortran
      x=x .and. 1
      v=x
  ```

**Example**

```python
 $:GPU_ATOMIC(atomic='update')
 x = square(x)
 $:GPU_ATOMIC(atomic='capture')
 x = square(x)
 v = x
```

</details>

------------------------------------------------------------------------------------------

### Miscellaneous Macros

<details>
 <summary><code>GPU_ROUTINE</code>: Compile a procedure for the GPU</summary>

**Macro Invocation**

Uses FYPP eval directive using `$:`

`$:GPU_ROUTINE(...)`

**Parameters**

| name            | data type   | Default Value | description                                                  |
|-----------------|-------------|---------------|--------------------------------------------------------------|
| `function_name` | string      | None          | Name of subroutine/function                                  |
| `parallelism`   | string list | None          | Parallelism granularity to use for this routine              |
| `nohost`        | boolean     | False         | Do not compile procedure code for CPU                        |
| `cray_inline`   | boolean     | False         | Inline procedure on cray compiler                            |
| `cray_noinline` | boolean     | False         | Never inline the procedure on the Cray compiler (exclusive with `cray_inline`; needs `function_name`) |
| `extraAccArgs`  | string      | None          | String of any extra arguments added to the OpenACC directive |
| `extraOmpArgs`  | string      | None          | String of any extra arguments added to the OpenMP directive  |



**Parameter Restrictions**

| name          | Restricted range                                  |
|---------------|---------------------------------------------------|
| `parallelism` | Valid elements: 'gang', 'worker', 'vector', 'seq' |

**Additional information**

- Function name only needs to be given when cray_inline is True
- Future capability is to parse function header for function name
- Routine parallelism is most commonly ``'[seq]'``

**Example**

```python
 $:GPU_ROUTINE(parallelism='[seq]')
 $:GPU_ROUTINE(function_name='s_matmult', parallelism='[seq]', cray_inline=True)
```

</details>

<details>
 <summary><code>GPU_DISPATCH</code>: Call the device variant of an OpenMP-offload library routine</summary>

**Macro Invocation**

Uses FYPP eval directive using `$:`

`$:GPU_DISPATCH()`

**Additional information**

- Emits `!$omp dispatch` in OpenMP builds and nothing otherwise (OpenACC has no equivalent).
- The next statement must be exactly `x = f(...)` or `call s(...)`. ifx rejects any other form,
  e.g. `s = s + f(...)`, with error #8989.
- Used for the oneMKL DFTI calls of the Intel GPU FFT in `m_fftw.fpp`.

**Example**

```python
 $:GPU_DISPATCH()
 ierr = DftiComputeForward(fwd_plan_gpu, data_real_gpu, data_cmplx_gpu)
```

</details>


------------------------------------------------------------------------------------------

## Writing GPU_ROUTINE Device Helpers

`GPU_ROUTINE` marks a subroutine or function as callable from within a GPU kernel
(an OpenACC `routine` or OpenMP `declare target` directive). The standard idiom for
pure, sequential per-thread helpers is:

```fortran
subroutine s_compute_mixture_coefficients(alpha_rho_K, alpha_K, rho_K, gamma_K, pi_inf_K, qv_K)

    $:GPU_ROUTINE(function_name='s_compute_mixture_coefficients', parallelism='[seq]', cray_inline=True)

    real(wp), dimension(num_fluids), intent(in) :: alpha_rho_K, alpha_K
    real(wp), intent(out)                       :: rho_K, gamma_K, pi_inf_K, qv_K
    ...
end subroutine s_compute_mixture_coefficients
```

**When to use it.** Extract a block into a `GPU_ROUTINE` helper when:

- Its work per call, roughly 50-100 or more FLOPs, is enough to amortize the call overhead
  on device. Below that threshold, the helper is justified only when the same block
  appears verbatim in three or more callers (duplication removal).
- The call is made from inside a `GPU_PARALLEL_LOOP` region, where ``parallelism='[seq]'``
  is correct for sequential per-thread work and the surrounding loop keeps the
  parallelism.

**Key idioms.**

- Always use ``parallelism='[seq]'`` for these helpers. `cray_inline=True` is required
  when the helper is called from other modules. The Cray compiler does not inline
  cross-file `routine` calls without it, and performance on that backend collapses
  silently. Helpers called only from their own module (e.g., the shear/bulk stress tensor
  pair in `m_riemann_state.fpp`) do not need it.
- `function_name=` is required when `cray_inline=True` (the Cray inline directive needs
  the explicit name).
- The `GPU_ROUTINE` directive belongs in the *definition*, not at the call site. The caller
  needs no annotation beyond being inside a `GPU_PARALLEL_LOOP`.

**Caller-loads, helper-computes.** Callers do all coordinate-indexed array loads from the
global state arrays (`qL_rs_vf`, `qR_rs_vf`, etc.) before the call. The helper receives only
scalars or small arrays with explicit-shape dimensioning. This pattern is required because
the `SF` indexing lambda used in solver loops is defined locally inside each solver's
`#:for NORM_DIR` block and cannot be referenced from a helper.

**Fixed-bound compatibility (amdflang, Intel GPUs).** Without `--case-optimization`, amdflang builds and
Intel GPU (ifx offload) builds must declare arrays sized by runtime parameters with an explicit constant bound.
The fypp switch `FIXED_BOUNDS` (`USING_AMD` or an Intel GPU build) selects those declarations. Use an explicit `n`
argument (e.g., `integer, intent(in) :: nf`) to dimension helpers as `dimension(nf)` instead of
`dimension(num_fluids)`. See `s_compute_interface_reynolds` in `src/simulation/m_riemann_state.fpp` for
the `#:if not MFC_CASE_OPTIMIZATION and FIXED_BOUNDS` guard pattern. Never guard on `USING_AMD` alone: the
source lint rejects it, because Intel GPU builds would keep runtime-sized locals, which IGC miscompiles. The guard is placed on the
dummy-argument declaration in the helper's definition, with matching guards on the callers' local
declarations so that the actual and dummy bounds agree.

**Declare scoping.** The `GPU_ROUTINE` directive must appear in the source file that
defines the routine. Helpers added to `m_riemann_state.fpp` are automatically in scope for
every solver module that `use`s it. No additional declare-target annotations are needed at
call sites.

## Module boundaries and NVHPC inlining

**Moving a device helper into another file can silently cost ~25% on NVHPC.** Since NVHPC has
no device LTO, MFC's only cross-file inlining is the two-pass `-Mextract=lib:` /
`-Minline=lib:` scheme in `cmake/MFCTargets.cmake`. That inliner **refuses any device routine
that has a subroutine call anywhere in its call tree** and reports:

```
subprogram not inlined -- missing prototype during crossing files: <name>
```

The refusal propagates to any caller of a refused routine. For a routine that must inline
across files, the following were measured on nvfortran 25.11 (A100):

| in the routine's body | inlines across files? |
|---|---|
| arithmetic, branches on module logicals, module array reads, early `return` | yes |
| a call to a scalar-returning function that is itself inlinable | yes (the callee need not be inlined) |
| a call to a **subroutine** | **no** |
| the routine *returns* a derived type or an array | **no** - never inlinable |

No build-level setting avoids the refusal. Since `-Mextract` always captures pre-inline source,
re-extracting in stages, compiling several files in one invocation, and
`levels:`/`maxsize:`/`name:`/`except:` all fail. The `-Mipa` flag (ignored in 25.x) also fails.
Cray and AMD do their own whole-program IPA and are unaffected, as are CPU builds. The problem
therefore appears as an NVHPC-only benchmark regression while every other job stays green.

**Symptom.** For unchanged source semantics, grind time regresses on NVHPC alone. Confirm by
comparing per-routine stack frames with `-Minfo=inline` and `-gpu=ptxinfo`, which are already
on. The fingerprint is `Function properties for ...` lines that jump from ~8 bytes to 200-350
bytes with matching `spill stores`/`spill loads`. In `ncu`, the same problem appears as
registers per thread going *down* while the kernel gets slower.

**Rule of thumb.** Draw a module boundary where inlining already fails, not in the middle of
a chain that currently inlines. Solver kernels never inlined
`s_compute_mixture_coefficients` or `s_compute_speed_of_sound` even before `m_eos` existed,
which makes that a free cut point. The phase chain those two call (`s_phase_coefficients` ->
`s_eos_coefficients` -> `s_reference_curve`) must stay in the same file as them. This is why
those four routines are in `src/common/m_eos.fpp` alongside the EOS operators, even though
mixture closure is not, strictly, an equation of state.

------------------------------------------------------------------------------------------

# Debugging Tools and Tips for GPUs

## OpenMP tools

```bash
OMP_DISPLAY_ENV=true | false | verbose
```

- If `true` or `verbose`, prints out the internal control values and environment variables at the beginning of the
  program
- `verbose` will also print out vendor-specific internal control values and environment variables

```bash
OMP_TARGET_OFFLOAD = MANDATORY | DISABLED | DEFAULT
```

- Quick way to turn off off-load (`DISABLED`) or make it abort if a GPU is not found (`MANDATORY`)
- As a first test, check whether the problem disappears when you drop back to the CPU.

```bash
OMP_THREAD_LIMIT=<positive_integer>
```

- Sets the maximum number of OpenMP threads to use in a contention group
- Might be useful in checking for issues with contention or race conditions

```bash
OMP_DISPLAY_AFFINITY=TRUE
```

- Will display affinity bindings for each OpenMP thread, containing the hostname, process
  identifier, OS thread identifier, OpenMP thread identifier, and affinity binding.

## Cray Compiler Tools

### Cray General Options

```bash
CRAY_ACC_DEBUG: 0 (off), 1, 2, 3 (very noisy)
```

- Dumps a time-stamped log line (`ACC: ...`) for every allocation, data transfer, kernel launch, wait, etc. Use it first when "nothing seems to run on the GPU".
- Outputs on STDERR by default. Can be changed by setting `CRAY_ACC_DEBUG_FILE`.
  - Recognizes `stderr`, `stdout`, and `process`.
  - `process` automatically generates a new file based on `pid` (each MPI process will have a different file)
- While this environment variable specifies ACC, it can be used for both OpenACC and OpenMP

```bash
CRAY_ACC_FORCE_EARLY_INIT=1
```

- Force full GPU initialization at program start so you can see start-up hangs immediately
- Default behavior without an environment variable is to defer initialization until first use
- Device initialization includes initializing the GPU vendor's low-level device runtime library (e.g., libcuda for NVIDIA GPUs) and establishing all necessary software contexts for interacting with the device

### Cray OpenACC Options

```bash
CRAY_ACC_PRESENT_DUMP_SAVE_NAMES=1
```

- Will cause `acc_present_dump()` to output variable names and file locations in addition to variable mappings
- Add `acc_present_dump()` around hotspots to help find problems with data movements
  - Helps more if adding `CRAY_ACC_DEBUG` environment variable

## NVHPC Compiler Options

### NVHPC General Options

```bash
STATIC_RANDOM_SEED=1
```

- Forces the seed returned by `RANDOM_SEED` to be constant such that it generates the same sequence of random
  numbers.
- Useful for testing issues with randomized data

```bash
NVCOMPILER_TERM=option[,option]
```

- `[no]debug`: Enables/disables just-in-time debugging (debugging invoked on error)
- `[no]trace`: Enables/disables stack traceback on error

### NVHPC OpenACC Options

```bash
NVCOMPILER_ACC_NOTIFY= <bitmask>
```

- Assign the environment variable to a bitmask to print out information to stderr for the following
  - kernel launches: 1
  - data transfers: 2
  - region entry/exit: 4
  - wait operation of synchronizations with the device: 8
  - device memory allocations and deallocations: 16
- 1 (kernels only) is the usual first step. A value of 3 (kernels + copies) is useful for
  "why is it so slow?"

```bash
NVCOMPILER_ACC_TIME=1
```

- Lightweight profiler
- Prints an end-of-run table with per-region and per-kernel times and bytes moved
- Do not use with CUDA profiler at the same time

```bash
NVCOMPILER_ACC_DEBUG=1
```

- Prints everything the runtime sees (host/device addresses, mapping events, present-table look-ups, etc.)
- Useful for "partially present" or "pointer went missing" errors.
- [Doc for NVCOMPILER_ACC_DEBUG](https://docs.nvidia.com/hpc-sdk/archive/20.9/pdf/hpc209openacc_gs.pdf)
  - Ctrl+F for `NVCOMPILER_ACC_DEBUG`

### NVHPC OpenMP Options

```bash
LIBOMPTARGET_PROFILE=run.json
```

- Emits a Chrome-trace (JSON) timeline you can open in chrome://tracing or Speedscope
- A lightweight profiler for cases where Nsight is overkill.
- Set the granularity in us via `LIBOMPTARGET_PROFILE_GRANULARITY` (default 500).

```bash
LIBOMPTARGET_INFO=<bitmask>
```

- Prints out different types of runtime information
- Human-readable log of data-mapping inserts/updates, kernel launches, copies, waits.
- Use it first for "why is nothing copied?"
- Flags
  - Print all data arguments upon entering an OpenMP device kernel: 0x01
  - Indicate when a mapped address already exists in the device mapping table: 0x02
  - Dump the contents of the device pointer map at kernel exit: 0x04
  - Indicate when an entry is changed in the device mapping table: 0x08
  - Print OpenMP kernel information from device plugins: 0x10
  - Indicate when data is copied to and from the device: 0x20

```bash
LIBOMPTARGET_DEBUG=1
```

- Developer-level trace (host-side)
- Much noisier than `INFO`
- Only works if the runtime was built with `-DOMPTARGET_DEBUG`.

```bash
LIBOMPTARGET_JIT_OPT_LEVEL=-O{0,1,2,3}
```

- Use this environment variable to change the pipeline that optimizes the embedded device code as part of the device JIT.
- The value corresponds to the `-O{0,1,2,3}` command line argument passed to clang.

```bash
LIBOMPTARGET_JIT_SKIP_OPT=1
```

- Use this environment variable to skip the optimization pipeline during JIT compilation.
- If set, the image will only be passed through the backend.
- The backend is invoked with the `LIBOMPTARGET_JIT_OPT_LEVEL` flag.

## AMD flang (amdflang) Known Issues

### Whole-image device codegen instability (worked around in the build)

amdflang generates device code for the whole image at link time. Once the image contains
enough OpenMP target regions, the device link's `Attributor` pass exceeds its
`AAPointerInfo` access cap on a heavily shared object. The pointer information then
becomes pessimistic, after which `OpenMPOpt`'s `__kmpc_parallel` cleanup fails for the
whole module. As a visible effect, adding (or removing) ANY kernel anywhere silently
regenerates UNTOUCHED kernels with far worse ISA. These kernels were measured to be
2.4-4.5x slower, with register spills and an extra 512 B of LDS in every kernel. A
wall-time A/B between two commits that differ in target-region count is confounded by this
whole-image effect.

MFC's build raises the cap with `-attributor-max-pi-accesses=16384`, which is passed to the offload
linker in `cmake/MFCTargets.cmake`. The higher cap restores full pointer precision for the whole image
and makes kernel quality independent of unrelated edits at the cost of a longer device link. If a
build's device link is unexpectedly slow, this flag is the reason. Do not remove it. Kernel
performance becomes nondeterministic across commits without it. The cap is unchanged in AFAR 24.3
([ROCm/llvm-project#4070](https://github.com/ROCm/llvm-project/issues/4070); fix proposed in
[#4094](https://github.com/ROCm/llvm-project/pull/4094)).

Without the flag, the failure signature is as follows. After a kernel is added, the resource
usage of unrelated kernels shifts image-wide (uniform LDS increase, scratch/spill jumps
visible in `rocprofv3` dispatch records) and previously fast kernels slow several-fold.

### Contended atomics and launch cost (measured on MI300A, AFAR 24.3)

- A `GPU_ATOMIC` update of a double lowers to a `flat_atomic_cmpswap` loop, which `-munsafe-fp-atomics` does not change
  on amdflang (checked in the device ISA). Many threads that add to one address serialize. For the roughly 900 shell
  cells of a 512 x 512 circle summing its gas mass, this sum took 700 us, compared with 56 us when the adds were spread
  over 32 sums (`ib_part`).
- A kernel's launch cost grows with the number of arrays it names. The general
  `s_accumulate_ib_face_fluxes` kernel (120 arguments) left a 0.5 ms host gap before every
  launch, and the mass-only `s_accumulate_ib_mass` (a few arrays) left a gap of 25 to 50 us.
  A kernel that the common case does not need should not carry the arrays of the rare ones.
- A `GPU_UPDATE` host/device round trip of a few bytes is a device sync costing about 0.5 ms. Skip it where the data are not
  read on the host (one rank needs no allreduce).

### Target regions inside Fortran BLOCK constructs are silently dropped

A `GPU_PARALLEL_LOOP` (OpenMP target region) written inside a Fortran `block ... end block`
construct compiles cleanly, but amdflang omits it from the device image while the host
still registers it. The first launch aborts with

    hsa_executable_get_symbol_by_name(__omp_offloading_..._l<line>.kd):
    HSA_STATUS_ERROR_INVALID_SYMBOL_NAME
    omptarget error: Failed to load kernel ...

followed by a segmentation fault. Never place a GPU kernel inside a `block` construct. Hoist
it into its own (module) subroutine with the locals passed as arguments. A minimal
reproducer runs correctly on AFAR 24.3. On AFAR 24.4 an MFC kernel inside a `block` (with a
`block`-local `firstprivate`) is present in the device image and passes its tests. The rule
can therefore be removed once CI no longer uses 24.3.

### Device heap allocations in kernels

A temporary whose size or layout amdflang cannot fix at compile time becomes a per-thread device heap
allocation (`__llvm_libc::gpu::allocate`, `malloc`, or `__kmpc_alloc_shared`) at every launch. CCE does the
same for some of them (`__cray_device_alloc_vla`), and NVHPC does it for a `GPU_ROUTINE` local sized at run time
(`DEVICE FORTRAN AUTO ALLOCATION FAILED` once the heap is exhausted). Such a kernel can run 30x slower and use gigabytes of
extra device memory. Not every use of these forms allocates, but each one has in MFC. Inside a GPU
kernel or `GPU_ROUTINE`, write the alternative instead:

| Can allocate | Write instead |
|---|---|
| Array constructor, `v = [a, b, c]` | Element stores, `v(1) = a; v(2) = b; v(3) = c` |
| Array-valued expression as an argument, `call f(x + s*n)` | Compute it into a fixed-size local first, then pass the local |
| `maxval`/`minval` of an expression, `maxval(1._wp/Re)` | `max(1._wp/Re(1), 1._wp/Re(2))`, or a loop |
| `norm2(a - b)`, or `norm2` of a local array (`s_cylinder_levelset` did) | `sqrt(d(1)**2 + d(2)**2 + d(3)**2)`, computed once into a scalar |
| `matmul`/`transpose` on locals or strided sections | Explicit loops, or contiguous fixed-size 3x3 locals |
| Private array sized at run time (`sys_size`, `num_fluids`) | Size it by a compile-time bound (`${AMD_SYS_SIZE_MAX}$`, `num_fluids_max`) |

The Frontier AMD CI lane runs `.github/scripts/check-device-allocs.py` on the built binaries and fails if any
kernel reaches an allocator. It names the kernel's routine and the call path; a justified exception goes in
`.github/scripts/device-alloc-allowlist.txt` with its reason. To check a local AFAR build, load the AFAR
modules and run `python3 .github/scripts/check-device-allocs.py build/install`.

Do not build with `-mmlir --enable-allocation-placement` or `-mmlir -fdynamic-heap-array` to remove these
allocations. On AFAR they miscompile mapped runtime-sized automatic arrays (the kernel's reads and writes of
them are deleted) until [llvm/llvm-project#244008](https://github.com/llvm/llvm-project/pull/244008) ships in
an AFAR release.

## Intel ifx (Intel GPUs) Notes

Intel GPU builds use ifx OpenMP offload (`--gpu mp`), tested on ALCF Aurora (PVC) with oneAPI 2026.1.

- **Compile kernels ahead of time.** With `MFC_INTEL_GPU_DEVICE` set (e.g. `pvc`, set by
  `./mfc.sh load -c aurora -m g`), CMake compiles for `spir64_gen` with `-device $MFC_INTEL_GPU_DEVICE`.
  Without it, the SPIR-V is JIT-compiled at every launch, which takes minutes for `simulation`.
- **`-fp-model=precise`** is added unless `--fastmath` is given: ifx defaults to `-fp-model=fast`,
  which moved a 6-equation relaxation result by 4e-11 on the GPU (CPU: 4e-15).
- **Fixed bounds.** Intel GPU builds take the `FIXED_BOUNDS` path (see the trap below), so
  without case optimization the amdflang limits apply: `num_fluids` <= 3, `nb` <= 3, `sys_size` <= 70.
  pre_process and post_process are host-only and keep runtime bounds.
- **Directives ifx rejects**, so ifx gets the amdflang branch of `omp_macros.fpp`:
  `defaultmap(firstprivate:...)`, `bind(teams,parallel)`, and `declare target device_type(...)`
  without an `enter`/`to` clause.
- **Don't call `matmul` in a device routine.** Inlined into a target region, it crashes ifx 2026.1
  at `-O1` and above (internal compiler error, segfault). Write the product out (`s_rotate` in `m_compute_levelset`).
  The source lint flags `matmul` in a `GPU_ROUTINE`; in a kernel body it compiles.
- **Host-only code reached from a kernel** (list-directed I/O, an abort routine) compiles cleanly,
  then fails at the device link: ``UnsupportedVarArgFunction ... error running 'llvm-spirv'``, with no
  source location.
- **Warning #8627** ("The FROM map-type is ignored for INTENT(IN) dummy arguments") is wrong: the
  update still copies. Do not widen intents for it.

Standalone reproducers: <https://github.com/sbryngelson/compiler-bugs/tree/main/intel>.

## Silent-Failure Traps {#silent-failure-traps}

Every entry here was measured. They share a failure mode in which the build stays green and
the answer is wrong, or one backend diverges from all the others.

- **Push a new value of a `GPU_DECLARE` module variable with `GPU_UPDATE`, never `GPU_ENTER_DATA(copyin=...)`.**
  A static (non-allocatable) declared variable is always present on the device with an infinite reference count.
  On AMD flang, `enter data map(to:)` therefore copies nothing and kernels read the old value (often 0). Only
  AMD is wrong, since Cray and NVHPC copy anyway. This was the bug in which amdflang read a stale `Re_size`
  (ROCm/llvm-project#2890, closed as conformant). The fix is `GPU_UPDATE(device=...)`, with no host copy needed.
- **Do not wrap `GPU_LOOP` in `GPU_PARALLEL` for spatial loops.** Because `GPU_LOOP` emits
  empty directives on Cray and AMD, such a loop runs serially with no diagnostic. Always
  use `GPU_PARALLEL_LOOP` / `END_GPU_PARALLEL_LOOP` for spatial loops.
- **An array whose bound is a device global** (`dimension(num_fluids)`,
  `dimension(num_species)`) may be passed to a device routine from a parallel-loop body, but
  **not from inside another ``GPU_ROUTINE(parallelism='[seq]')``**. Cray OpenACC rejects the
  second form with `ftn-7066 ... Global in accelerator routine without declare` at whatever
  line it gave up on. The reported line is not the cause, since removing one trigger moves
  the message forward to the next call. Only the plain lanes fail, because
  `--case-optimization` turns those bounds into `parameter`s. The signature is a green
  case-opt lane next to a failing plain one. Form such a call in the loop body and pass
  scalars deeper. All of `cray_inline`, a `num_fluids_max` bound and dropping optional
  dummies were tried, and none avoids it.
- **A device routine containing any `GPU_LOOP` must be called with scalars, never with an
  array element.** On Cray OpenACC 19.0.0 through 21.0.2 at `-O2` (`-O0` and `-O1` are
  correct, OpenMP offload is unaffected), the element is misaddressed. An `intent(in)`
  element reads as garbage and an `intent(out)` element is never written. Every `routine`
  level is affected, including a conforming `loop vector` inside `routine vector`. Either
  ingredient alone is fine, which is why a call like `s_compute_pressure(q%%sf(j,k,l), ...)`
  into a loop-free helper works. Copy elements into locals before the call and receive into
  a local. Do not delete the `seq` directives instead. They are the idiom that every device
  routine here uses. See [#1815](https://github.com/MFlowCode/MFC/issues/1815).
- **Call `m_thermochem` species routines from the kernel, not from inside a
  `GPU_ROUTINE`.** For Cray OpenMP, calling `get_species_*` from within a device routine
  causes a runtime `Memory access fault by GPU node-N` on the first step, while every other
  backend runs. The build is clean, and only a case that executes this path shows the
  fault. Evaluate them at the call site and pass the arrays in.
- **nvfortran 23.11 and 24.1 segfault** (`fort2 TERMINATED by signal 11`) on a caller that
  passes a `parameter` array from `m_thermochem`, such as `molecular_weights`, into a
  declare-target routine. Read such arrays directly in the kernel, or pass a plain local
  computed from them.
- **nvfortran 25.5-26.3 `-mp=gpu` segfault** (`fort2 TERMINATED by signal 11` in `hlscrub`).
  The compiler's store-forwarding pass reads the address of the CPU fallback's argument pack
  as an ILI index and faults when that symbol index exceeds the routine's ILI table. A file
  whose routines all hold one small kernel (thousands of symbols, a 2-4K table) is at risk,
  and edits only move the crash. Keep a routine's kernel work in one kernel instead of
  splitting it into several small routines.
- **On Intel GPUs, runtime-sized locals in device routines give wrong answers.** IGC (oneAPI 2026.1)
  miscompiles an automatic array such as `real(wp) :: a(num_fluids)` in a declare-target routine at
  its default optimization: results come out Infinity or NaN, or slightly wrong. CPU ifx is correct.
  The link prints `VLA has been detected, the private memory size is set to ...`. Raising
  `IGC_ForcePerThreadPrivateMemorySize` does not help. This is why Intel GPU builds take the
  `FIXED_BOUNDS` path. A new helper with a runtime-sized local that is not under a `FIXED_BOUNDS`
  guard reproduces it, and no CI job runs on Intel GPUs. The source lint
  (`check_intel_gpu_device_vlas` in `toolchain/mfc/lint_source.py`) catches it instead. It reads the
  fypp branches as a non-case-optimized Intel GPU build would, and flags a `GPU_ROUTINE` local, or a
  local in a kernel's `private` list, whose extent is not a literal, a parameter or a fypp constant.
- **The `FIXED_BOUNDS` fypp guards are load-bearing for performance.** They swap a
  device-global array bound for a literal in `src/common/include/shared_parallel_macros.fpp`
  and its use sites. On PVC they also halve grind time (the runtime-sized locals go to scratch).
  On AFAR 24.3, `USING_AMD = False` (no case optimization) gives correct
  results but runs 4-5x slower. Private arrays sized by runtime globals move from registers
  to scratch. The WENO kernel goes from 0 to 400 B of scratch per thread and runs 11x
  slower, and the HLLC kernel runs 4.9x slower. On AFAR 23.2.x, this setting also produced
  NaNs in CBC, `wave_speeds=2`, IBM, surface tension, QBMM, viscous, and MHD HLLD cases.
  AFAR 24.4 is no better. On Frontier, the `./mfc.sh bench` grind time without the guards is
  4.5-5.9x worse in every finite-volume case. The IGR grind time is unchanged (IGR uses no
  WENO or Riemann solver). In that build, a runtime-sized local array in a kernel is
  heap-allocated, with a call to the device `malloc` (`__llvm_libc::gpu::allocate`) and
  `free` per thread per launch. These calls go from 0 to 5-6 in WENO kernels and from 0 to 8
  in the LF solver. Removing the guards needs a benchmark, not just the tests.
- **`#:set MFC_OMP_PRESENT_ALLOCATABLE = True` is a per-file opt-in** (`m_rhs`, `m_weno`,
  `m_riemann_solver_hllc`) that makes the AMD OpenMP kernels assume allocatables are already
  present. A file may opt in only if every array a kernel names is allocated whenever that
  kernel launches (name a conditionally allocated array only under its condition).
  Otherwise, the launch aborts.
- **Do not `GPU_UPDATE` a strided array section on AMD flang.** `GPU_UPDATE` of a sub-box
  such as `q%%sf(a:b, c:d, e:f)` emits correct OpenMP, but amdflang copies `size(section)`
  contiguous elements from the first one. Only the leading run is written where it is named,
  and the rest overwrites neighbouring cells with no error. A leading section (`arr(1:n)`,
  or a fixed trailing index such as `freg(d)%%lo(:,:,:,k)`) is contiguous and safe. Move a
  sub-box with a pack/unpack device kernel instead (`s_amr_pack_unpack_block_st`).
- **Assign every GPU-private scalar unconditionally before any conditional use.** Because a
  private copy is not initialised from the host value (only `firstprivate` is), a scalar
  written only under an `if` is undefined on the threads that skip the write. PR #2330 had
  `if (ib_id > 0) g = ib_id` inside the `GPU_PARALLEL_LOOP` of `s_ib_shell_mass`
  (`src/simulation/m_ibm.fpp`). On NVHPC 25.5 (A100 and H200, OpenACC and OpenMP) `g` was
  undefined for cells with `ib_id <= 0`. The shell gas mass sum stayed 0, the `ib_mass_relax`
  correction was silently inert, and 13 moving-body tests failed on NVIDIA. CPU, Cray and
  amdflang happened to behave. The bug was found with debug prints on an A100 and fixed by
  `g = max(ib_id, 0)`. In review of PR #2329, the same pattern (`i`, `g`, `sh` set only under
  `if (wc_on(c) == 1)`) appeared in the heat-booking loop of `s_accumulate_ib_face_fluxes` and
  was hardened. Give each private scalar a safe default, and clamp or guard any array index
  taken from a marker id that can be `<= 0`. To find candidates, run
  ``grep -nE 'if \(.*\) [a-z_]+ = ' src/simulation/*.fpp``. Each hit inside a GPU loop needs a
  human check of its context, because this command over-matches (about 260 hits on the tree at
  the time of writing).
- **A device routine that NVHPC leaves as a call can read a module array stale.**
  `s_accumulate_ib_mass` (`src/simulation/m_ibm.fpp`) took the face mass flux through
  `f_ib_face_mass`, which reads the module array `flux_rs_vf`. NVHPC 25.11 inlined the
  subroutine into its caller and, in that copy, called `f_ib_face_mass` instead of inlining
  it (`-Minfo=accel` lists what each kernel inlined). For OpenACC on an A100, the call
  returned the fluxes of the first RHS evaluation at every step, while
  `flux_rs_vf(j, k, l, 1)` in the same kernel read the current ones. As a result,
  `ib_mass_relax` did nothing for a fixed body without IB output (#2414). NVHPC 25.5 OpenACC
  behaved the same, and OpenMP offload was correct. The larger kernel of
  `s_accumulate_ib_face_fluxes` inlines the same routine and was also correct. The fix reads
  the array in the kernel body.
- **Pass a named array, never an array expression, to a device routine.** In a `GPU_ROUTINE`
  called from a kernel, an actual argument such as `wall_loc + d*wall_normal` needs a
  temporary. NVHPC does not inline the callee ("array reshaping not enabled" in
  `-Minfo=inline`) and builds the temporary on the device heap at every call. In
  `s_wall_fill` (`src/simulation/m_ibm.fpp`, `ib_wall_order = 2`), two such calls made the
  ghost-point kernel of `s_ibm_correct_state` 80 times slower on an A100 (NVHPC 25.11: 58 us
  to 4.6 ms on a 20-particle cloud, +62 % per step), with correct results. Assign the
  expression to a local array first. Look for the remark in the build's `-Minfo` output, or
  for one kernel that dominates an `nsys` profile after a small change.
- **In a kernel body, assign an array-valued function's result straight to a private array that is not
  among its arguments.** When the result is used in an expression (`f_ib_cell_xyz(i, j, k) - center`) or
  overwrites an argument (`r = f_cyl_to_cart(r)`), NVHPC 25.5 (OpenACC and OpenMP) puts the result in a
  temporary in the host routine. The kernel then shares it across all threads, whether the call is inlined
  or not. `-Minfo` lists it as a numbered copy of the result name, `default present(xyz8(:))` (OpenACC) or
  `implicit map(tofrom:xyz8(:))` (OpenMP). In PR #2605, the IB marker kernels raced on this
  temporary, and a sphere marked no cells. The moving-wall force of `s_accumulate_ib_face_fluxes` raced in
  the same way. AMD and Cray were correct. Write `x = f(...)`, then `x = x - c`.
- **Do not bound a `GPU_UPDATE` array section with a local scalar that nothing else reads.** In
  `s_mg_exchange` (`src/simulation/m_multigrid_exchange.fpp`), `nt = ...` followed by
  ``GPU_UPDATE(host='[mg_send_buf(1:nt)]')`` compiled under NVHPC 26.3 OpenMP to an update of length
  zero: the assignment was dropped, since only the directive read `nt`. MPI then sent uninitialised
  host memory, the multigrid ghost layers at rank seams stayed zero, and the 2-rank projection tests
  missed their goldens by 2% with no error. OpenACC was correct, and a `print` of `nt` hid it. Bound
  the section with a stored value (`mg_buf_len(lv)`), or update the whole array.
- **Run `GPU_UPDATE(device=...)` and `GPU_ENTER_DATA` of static module data only after the
  rank is bound to its GPU.** `s_mpi_initialize` (`src/common/m_mpi_common.fpp`) updated
  `num_procs` and `proc_rank` on the device before `s_initialize_mpi_domain`
  (`src/simulation/m_start_up.fpp`) called `acc_set_device_num` / `omp_set_default_device`.
  The update went to the default device, which means that a rank bound to another device
  kept an uninitialised copy. `f_local_rank_owns_location` then returned `.true.` on both
  ranks. The collision force was applied twice and summed. The bug was reproduced on an
  NVIDIA A100 as a deterministic difference between `-g 0` and `-g 0 2`. AMD CI hides it
  because each rank sees one GPU and the binding is a no-op. Test a 2-rank GPU change with
  both ranks on one GPU and on two GPUs. The fix is #2371.
- **A CI result that looks like a code failure can be the harness.** A Phoenix lane that hits its
  Slurm time limit, or a launch failure such as `Submitting batch file for Interactive failed`, is
  no result for the PR. Check the job log for `TIMEOUT` before reading it as a code failure. At the
  time of writing, NVHPC 25.5 and 25.11 differ by 1.8% on chemistry test `124D7972` (issue #2181).
  A lane on another compiler version that disagrees with a golden file is therefore not yet
  evidence of a regression.
- `@:ACC_SETUP_VFs` and `@:ACC_SETUP_SFs` compile only under Cray. Around MPI, use
  `GPU_UPDATE(host=...)` before a send and `GPU_UPDATE(device=...)` after a receive.

------------------------------------------------------------------------------------------

## Compiler Documentation

- [Cray & OpenMP Docs](https://cpe.ext.hpe.com/docs/24.11/cce/man7/intro_openmp.7.html#environment-variables)
- [Cray & OpenACC Docs](https://cpe.ext.hpe.com/docs/24.11/cce/man7/intro_openacc.7.html#environment-variables)
- [NVHPC & OpenACC Docs](https://docs.nvidia.com/hpc-sdk/compilers/hpc-compilers-user-guide/index.html?highlight=NVCOMPILER_#environment-variables)
- [NVHPC & OpenMP Docs](https://docs.nvidia.com/hpc-sdk/compilers/hpc-compilers-user-guide/index.html?highlight=NVCOMPILER_#id2)
- [LLVM & OpenMP Docs](https://openmp.llvm.org/design/Runtimes.html)
  - NVHPC is built on top of LLVM
- [OpenMP Docs](https://www.openmp.org/spec-html/5.1/openmp.html)
- [OpenACC Docs](https://www.openacc.org/sites/default/files/inline-files/OpenACC.2.7.pdf)
