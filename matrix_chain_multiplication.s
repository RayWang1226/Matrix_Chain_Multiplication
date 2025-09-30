.text
.globl matrix_chain_multiplication

# Matrix Chain Multiplication using Dynamic Programming
# Input: a0=matrices**, a1=rows*, a2=cols*, a3=count
# Returns: pointer to result matrix, or 0 on error
matrix_chain_multiplication:
    # Stack frame setup
    addi sp, sp, -64
    sw ra, 60(sp)
    sw s0, 56(sp)   # matrices**
    sw s1, 52(sp)   # rows*
    sw s2, 48(sp)   # cols*
    sw s3, 44(sp)   # count
    sw s4, 40(sp)   # dp table
    sw s5, 36(sp)   # split table
    sw s6, 32(sp)   # dimensions array
    sw s7, 28(sp)   # temp storage
    sw s8, 24(sp)   # temp storage
    sw s9, 20(sp)   # temp storage
    sw s10, 16(sp)  # temp storage
    sw s11, 12(sp)  # temp storage
    
    # Validate input parameters
    beqz a0, error_exit     # matrices == NULL
    beqz a1, error_exit     # rows == NULL
    beqz a2, error_exit     # cols == NULL
    li t0, 1
    blt a3, t0, error_exit  # count < 1
    
    mv s0, a0    # matrices**
    mv s1, a1    # rows*
    mv s2, a2    # cols*
    mv s3, a3    # count
    
    # Handle single matrix case
    li t0, 1
    beq s3, t0, copy_single_matrix
    
    # Validate matrix dimensions for chain multiplication
    li t0, 1            # i = 1
validate_loop:
    bge t0, s3, validation_done
    
    # Check if cols[i-1] == rows[i]
    slli t1, t0, 2      # i * 4
    add t2, s1, t1      # &rows[i]
    lw t3, 0(t2)        # rows[i]
    
    addi t4, t1, -4     # (i-1) * 4
    add t2, s2, t4      # &cols[i-1]
    lw t4, 0(t2)        # cols[i-1]
    
    bne t4, t3, error_exit  # cols[i-1] != rows[i]
    
    addi t0, t0, 1
    j validate_loop
    
validation_done:
    # Create dimensions array: [rows[0], cols[0], cols[1], ..., cols[n-1]]
    # This gives us the dimensions needed for DP
    addi t0, s3, 1      # n+1 elements
    slli t0, t0, 2      # * 4 bytes
    mv a0, t0
    call malloc         # allocate dimensions array (n + 1) * 4 bytes
    beqz a0, error_exit
    mv s6, a0           # dimensions array
    
    # Fill dimensions array
    lw t0, 0(s1)        # rows[0]
    sw t0, 0(s6)        # dim[0] = rows[0]
    li t1, 0            # i = 0
fill_dims_loop:
    bge t1, s3, dims_done
    slli t2, t1, 2      # i * 4
    add t3, s2, t2      # &cols[i]
    lw t4, 0(t3)        # cols[i]
    addi t5, t1, 1      # i + 1
    slli t5, t5, 2      # (i+1) * 4
    add t6, s6, t5      # &dim[i+1]
    sw t4, 0(t6)        # dim[i+1] = cols[i]
    addi t1, t1, 1
    j fill_dims_loop
    
dims_done:
    # Allocate DP table: dp[n][n] where n = count
    mul t0, s3, s3      # n * n
    slli t0, t0, 2      # * 4 bytes
    mv a0, t0
    call malloc
    beqz a0, cleanup_dims
    mv s4, a0           # dp table
    
    # Initialize DP table to 0
    mv a0, s4           # destination
    mv a1, zero         # value
    mul t0, s3, s3      # n * n
    slli t0, t0, 2      # * 4 bytes
    mv a2, t0           # size
    call memset
    
    # Allocate split table: split[n][n]
    mul t0, s3, s3      # n * n
    slli t0, t0, 2      # * 4 bytes
    mv a0, t0
    call malloc
    beqz a0, cleanup_dp
    mv s5, a0           # split table
    
    # Fill DP table using standard matrix chain multiplication algorithm
    # for (len = 2; len <= n; len++)
    li s7, 2            # len = 2
outer_loop:
    bgt s7, s3, dp_done # len > n
    
    # for (i = 0; i <= n - len; i++)
    li s8, 0            # i = 0
    sub t0, s3, s7      # n - len
middle_loop:
    bgt s8, t0, next_len # i > n - len
    
    add s9, s8, s7      # j = i + len - 1
    addi s9, s9, -1
    
    # Initialize dp[i][j] to maximum value
    mul t1, s8, s3      # i * n
    add t1, t1, s9      # + j
    slli t1, t1, 2      # * 4
    add t1, s4, t1      # &dp[i][j]
    li t2, 0x7FFFFFFF   # max int value
    sw t2, 0(t1)        # dp[i][j] = max_int
    
    # for (k = i; k < j; k++)
    mv s10, s8          # k = i
inner_loop:
    bge s10, s9, next_i # k >= j
    
    # Calculate cost = dp[i][k] + dp[k+1][j] + dim[i]*dim[k+1]*dim[j+1]
    # Get dp[i][k]
    mul t1, s8, s3      # i * n
    add t1, t1, s10     # + k
    slli t1, t1, 2      # * 4
    add t1, s4, t1      # &dp[i][k]
    lw t2, 0(t1)        # dp[i][k]
    
    # Get dp[k+1][j]
    addi t3, s10, 1     # k + 1
    mul t4, t3, s3      # (k+1) * n
    add t4, t4, s9      # + j
    slli t4, t4, 2      # * 4
    add t4, s4, t4      # &dp[k+1][j]
    lw t5, 0(t4)        # dp[k+1][j]
    
    add t6, t2, t5      # dp[i][k] + dp[k+1][j]
    
    # Get dim[i] * dim[k+1] * dim[j+1]
    slli t1, s8, 2      # i * 4
    add t1, s6, t1      # &dim[i]
    lw t2, 0(t1)        # dim[i]
    
    addi t3, s10, 1     # k + 1
    slli t3, t3, 2      # (k+1) * 4
    add t3, s6, t3      # &dim[k+1]
    lw t4, 0(t3)        # dim[k+1]
    
    addi t3, s9, 1      # j + 1
    slli t3, t3, 2      # (j+1) * 4
    add t3, s6, t3      # &dim[j+1]
    lw t5, 0(t3)        # dim[j+1]
    
    mul t2, t2, t4      # dim[i] * dim[k+1]
    mul t2, t2, t5      # * dim[j+1]
    
    add t6, t6, t2      # total cost
    
    # Check if this is better than current best
    mul t1, s8, s3      # i * n
    add t1, t1, s9      # + j
    slli t1, t1, 2      # * 4
    add t1, s4, t1      # &dp[i][j]
    lw t2, 0(t1)        # current dp[i][j]
    
    bge t6, t2, next_k  # if cost >= current, skip
    
    # Update dp[i][j] and split[i][j]
    sw t6, 0(t1)        # dp[i][j] = cost
    
    # Update split[i][j] = k
    mul t3, s8, s3      # i * n
    add t3, t3, s9      # + j
    slli t3, t3, 2      # * 4
    add t3, s5, t3      # &split[i][j]
    sw s10, 0(t3)       # split[i][j] = k
    
next_k:
    addi s10, s10, 1    # k++
    j inner_loop
    
next_i:
    addi s8, s8, 1      # i++
    j middle_loop
    
next_len:
    addi s7, s7, 1      # len++
    j outer_loop
    
dp_done:
    # Now construct the result using the optimal split
    # Call recursive function to build result
    li a0, 0            # i = 0
    addi a1, s3, -1     # j = n-1
    # Pass additional parameters through registers
    mv a2, s0           # matrices**
    mv a3, s1           # rows*
    mv a4, s2           # cols*
    mv a5, s3           # count
    mv a6, s5           # split table
    mv a7, s6           # dimensions array
    call construct_optimal_matrix
    
    # Clean up DP tables
    mv s7, a0           # save result
    
    beqz s4, skip_dp_free
    mv a0, s4
    call free
skip_dp_free:
    
    beqz s5, skip_split_free
    mv a0, s5
    call free
skip_split_free:
    
    beqz s6, skip_dims_free
    mv a0, s6
    call free
skip_dims_free:
    
    mv a0, s7           # restore result
    j cleanup

construct_optimal_matrix:
    # Input: a0=i, a1=j, a2=matrices**, a3=rows*, a4=cols*, a5=count, a6=split, a7=dims
    # Returns: pointer to result matrix
    addi sp, sp, -48
    sw ra, 44(sp)
    sw s0, 40(sp)       # i
    sw s1, 36(sp)       # j
    sw s2, 32(sp)       # matrices**
    sw s3, 28(sp)       # rows*
    sw s4, 24(sp)       # cols*
    sw s5, 20(sp)       # count
    sw s6, 16(sp)       # split table
    sw s7, 12(sp)       # dimensions array
    sw s8, 8(sp)        # left result
    sw s9, 4(sp)        # right result
    
    mv s0, a0           # i
    mv s1, a1           # j
    mv s2, a2           # matrices**
    mv s3, a3           # rows*
    mv s4, a4           # cols*
    mv s5, a5           # count
    mv s6, a6           # split table
    mv s7, a7           # dimensions array
    
    # Base case: single matrix
    beq s0, s1, return_single_matrix
    
    # Get optimal split point
    mul t0, s0, s5      # i * count
    add t0, t0, s1      # + j
    slli t0, t0, 2      # * 4
    add t0, s6, t0      # &split[i][j]
    lw t1, 0(t0)        # k = split[i][j]
    
    # Recursively construct left part: construct_optimal_matrix(i, k)
    mv a0, s0           # i
    mv a1, t1           # k
    mv a2, s2           # matrices**
    mv a3, s3           # rows*
    mv a4, s4           # cols*
    mv a5, s5           # count
    mv a6, s6           # split table
    mv a7, s7           # dimensions array
    sw t1, 0(sp)        # save k
    call construct_optimal_matrix
    mv s8, a0           # left result
    lw t1, 0(sp)        # restore k
    
    # Recursively construct right part: construct_optimal_matrix(k+1, j)
    addi a0, t1, 1      # k + 1
    mv a1, s1           # j
    mv a2, s2           # matrices**
    mv a3, s3           # rows*
    mv a4, s4           # cols*
    mv a5, s5           # count
    mv a6, s6           # split table
    mv a7, s7           # dimensions array
    call construct_optimal_matrix
    mv s9, a0           # right result
    
    # Multiply left and right results
    # Get dimensions from dimensions array
    slli t0, s0, 2      # i * 4
    add t0, s7, t0      # &dims[i]
    lw a2, 0(t0)        # rows = dims[i]
    
    lw t1, 0(sp)        # restore k
    addi t1, t1, 1      # k + 1
    slli t1, t1, 2      # (k+1) * 4
    add t1, s7, t1      # &dims[k+1]
    lw a3, 0(t1)        # cols_a = dims[k+1]
    
    addi t0, s1, 1      # j + 1
    slli t0, t0, 2      # (j+1) * 4
    add t0, s7, t0      # &dims[j+1]
    lw a4, 0(t0)        # cols_b = dims[j+1]
    
    mv a0, s8           # left matrix
    mv a1, s9           # right matrix
    call multiply_two_matrices
    mv t2, a0           # final result
    
    # Free intermediate results
    beqz s8, skip_left_free
    mv a0, s8
    call free
skip_left_free:
    
    beqz s9, skip_right_free
    mv a0, s9
    call free
skip_right_free:
    
    mv a0, t2           # return final result
    j construct_cleanup

return_single_matrix:
    # Return copy of single matrix
    slli t0, s0, 2      # i * 4
    add t1, s2, t0      # &matrices[i]
    lw t2, 0(t1)        # matrices[i] - the actual matrix pointer
    beqz t2, return_null_matrix
    
    # Get dimensions
    add t0, s3, t0      # &rows[i] (reuse t0)
    lw t3, 0(t0)        # rows[i]
    slli t0, s0, 2      # i * 4 again
    add t0, s4, t0      # &cols[i]
    lw t4, 0(t0)        # cols[i]
    
    mul t0, t3, t4      # total elements
    slli t0, t0, 2      # * 4 bytes
    
    mv a0, t0
    call malloc
    beqz a0, return_null_matrix
    
    mv a1, t2           # source matrix
    mv a2, t0           # size
    call memcpy
    j construct_cleanup

return_null_matrix:
    li a0, 0

construct_cleanup:
    lw ra, 44(sp)
    lw s0, 40(sp)
    lw s1, 36(sp)
    lw s2, 32(sp)
    lw s3, 28(sp)
    lw s4, 24(sp)
    lw s5, 20(sp)
    lw s6, 16(sp)
    lw s7, 12(sp)
    lw s8, 8(sp)
    lw s9, 4(sp)
    addi sp, sp, 48
    ret

copy_single_matrix:
    # Simple case: just copy the single matrix
    lw t0, 0(s1)        # rows[0]
    lw t1, 0(s2)        # cols[0] 
    mul t2, t0, t1      # elements
    slli t2, t2, 2      # bytes
    
    # Validate matrix pointer
    lw t3, 0(s0)        # matrices[0]
    beqz t3, error_exit
    
    mv a0, t2
    call malloc
    beqz a0, error_exit
    mv s7, a0
    
    mv a0, s7           # destination
    mv a1, t3           # source
    mv a2, t2           # size
    call memcpy
    
    mv a0, s7
    j cleanup

# Multiply two matrices: A(rows_a x cols_a) * B(cols_a x cols_b) -> C(rows_a x cols_b)
# Input: a0=A, a1=B, a2=rows_a, a3=cols_a, a4=cols_b
# Returns: new matrix in a0, or 0 on error
multiply_two_matrices:
    addi sp, sp, -40
    sw ra, 36(sp)
    sw s0, 32(sp)   # matrix A
    sw s1, 28(sp)   # matrix B
    sw s2, 24(sp)   # rows_a
    sw s3, 20(sp)   # cols_a
    sw s4, 16(sp)   # cols_b
    sw s5, 12(sp)   # result matrix
    sw s6, 8(sp)    # loop counter i
    sw s7, 4(sp)    # loop counter j
    
    # Validate inputs
    beqz a0, mult_error     # A == NULL
    beqz a1, mult_error     # B == NULL
    beqz a2, mult_error     # rows_a == 0
    beqz a3, mult_error     # cols_a == 0
    beqz a4, mult_error     # cols_b == 0
    
    mv s0, a0       # A
    mv s1, a1       # B
    mv s2, a2       # rows_a
    mv s3, a3       # cols_a  
    mv s4, a4       # cols_b
    
    # Allocate result matrix
    mul t0, s2, s4      # rows_a * cols_b
    slli t0, t0, 2      # * 4
    mv a0, t0
    call malloc
    beqz a0, mult_error
    mv s5, a0           # result matrix
    
    # Initialize result matrix to zero
    mv a0, s5           # destination
    mv a1, zero         # value = 0
    mul t0, s2, s4      # rows_a * cols_b
    slli t0, t0, 2      # * 4 bytes
    mv a2, t0           # size
    call memset
    
    # Triple nested loop: C[i][j] = sum(A[i][k] * B[k][j])
    li s6, 0            # i = 0
row_loop:
    bge s6, s2, mult_done   # i >= rows_a
    li s7, 0            # j = 0
    
col_loop:
    bge s7, s4, next_row    # j >= cols_b
    li t2, 0            # sum = 0
    li t3, 0            # k = 0
    
sum_loop:
    bge t3, s3, store_sum   # k >= cols_a
    
    # A[i][k] = A + (i * cols_a + k) * 4
    mul t4, s6, s3      # i * cols_a
    add t4, t4, t3      # + k
    slli t4, t4, 2      # * 4
    add t4, s0, t4      # + A base
    lw t4, 0(t4)        # A[i][k]
    
    # B[k][j] = B + (k * cols_b + j) * 4  
    mul t5, t3, s4      # k * cols_b
    add t5, t5, s7      # + j
    slli t5, t5, 2      # * 4
    add t5, s1, t5      # + B base
    lw t5, 0(t5)        # B[k][j]
    
    # sum += A[i][k] * B[k][j]
    mul t4, t4, t5
    add t2, t2, t4
    
    addi t3, t3, 1      # k++
    j sum_loop
    
store_sum:
    # C[i][j] = C + (i * cols_b + j) * 4
    mul t4, s6, s4      # i * cols_b
    add t4, t4, s7      # + j
    slli t4, t4, 2      # * 4
    add t4, s5, t4      # + C base
    sw t2, 0(t4)        # C[i][j] = sum
    
    addi s7, s7, 1      # j++
    j col_loop
    
next_row:
    addi s6, s6, 1      # i++
    j row_loop
    
mult_done:
    mv a0, s5           # return result
    j mult_cleanup

mult_error:
    li a0, 0            # return NULL on error

mult_cleanup:
    lw ra, 36(sp)
    lw s0, 32(sp)
    lw s1, 28(sp)
    lw s2, 24(sp)
    lw s3, 20(sp)
    lw s4, 16(sp)
    lw s5, 12(sp)
    lw s6, 8(sp)
    lw s7, 4(sp)
    addi sp, sp, 40
    ret

cleanup_dp:
    beqz s4, cleanup_dims
    mv a0, s4
    call free
cleanup_dims:
    beqz s6, error_exit
    mv a0, s6
    call free
error_exit:
    li a0, 0            # return NULL on error

cleanup:
    lw ra, 60(sp)
    lw s0, 56(sp)
    lw s1, 52(sp)
    lw s2, 48(sp)
    lw s3, 44(sp)
    lw s4, 40(sp)
    lw s5, 36(sp)
    lw s6, 32(sp)
    lw s7, 28(sp)
    lw s8, 24(sp)
    lw s9, 20(sp)
    lw s10, 16(sp)
    lw s11, 12(sp)
    addi sp, sp, 64
    ret

.extern malloc
.extern free  
.extern memcpy
.extern memset
