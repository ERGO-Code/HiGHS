; DEBUG (temporary): check that BLAS calls preserve the registers that the
; Windows x64 calling convention requires a callee to preserve. Built only with
; the CMake option HIPO_BLAS_CHECK, for MSVC on x64 (ml64).
;
; void hipo_check_call(void (*thunk)(void*), void* ctx, uint64_t* out,
;                      const uint64_t* sentinels);
;
; Loads sentinels into xmm6-xmm15, rbx, rbp, rsi, rdi, r12-r15, calls
; thunk(ctx), and stores what those registers hold afterwards into out, with
; MXCSR:
;   sentinels: [0..19] xmm6-xmm15 (two qwords each), [20..27] rbx, rbp, rsi,
;              rdi, r12, r13, r14, r15
;   out:       the same layout, then the low 32 bits of out[28] are MXCSR
; The values that the caller had in these registers are saved and restored.

.code

hipo_check_call PROC FRAME
    ; save the caller's nonvolatile registers
    push    rbx
    .pushreg rbx
    push    rbp
    .pushreg rbp
    push    rsi
    .pushreg rsi
    push    rdi
    .pushreg rdi
    push    r12
    .pushreg r12
    push    r13
    .pushreg r13
    push    r14
    .pushreg r14
    push    r15
    .pushreg r15
    ; [rsp, rsp+32): shadow space for the call; [rsp+32]: out; [rsp+48,
    ; rsp+208): xmm6-xmm15. On entry rsp is 8 off a 16-byte boundary, the
    ; pushes keep it so, and 216 brings it to a boundary, as needed at a call.
    sub     rsp, 216
    .allocstack 216
    movdqa  xmmword ptr [rsp+48], xmm6
    .savexmm128 xmm6, 48
    movdqa  xmmword ptr [rsp+64], xmm7
    .savexmm128 xmm7, 64
    movdqa  xmmword ptr [rsp+80], xmm8
    .savexmm128 xmm8, 80
    movdqa  xmmword ptr [rsp+96], xmm9
    .savexmm128 xmm9, 96
    movdqa  xmmword ptr [rsp+112], xmm10
    .savexmm128 xmm10, 112
    movdqa  xmmword ptr [rsp+128], xmm11
    .savexmm128 xmm11, 128
    movdqa  xmmword ptr [rsp+144], xmm12
    .savexmm128 xmm12, 144
    movdqa  xmmword ptr [rsp+160], xmm13
    .savexmm128 xmm13, 160
    movdqa  xmmword ptr [rsp+176], xmm14
    .savexmm128 xmm14, 176
    movdqa  xmmword ptr [rsp+192], xmm15
    .savexmm128 xmm15, 192
    .endprolog

    mov     rax, rcx                      ; thunk
    mov     rcx, rdx                      ; its argument, ctx
    mov     qword ptr [rsp+32], r8        ; out, needed after the call

    ; load the sentinels (r9 = sentinels)
    movdqu  xmm6, xmmword ptr [r9+0]
    movdqu  xmm7, xmmword ptr [r9+16]
    movdqu  xmm8, xmmword ptr [r9+32]
    movdqu  xmm9, xmmword ptr [r9+48]
    movdqu  xmm10, xmmword ptr [r9+64]
    movdqu  xmm11, xmmword ptr [r9+80]
    movdqu  xmm12, xmmword ptr [r9+96]
    movdqu  xmm13, xmmword ptr [r9+112]
    movdqu  xmm14, xmmword ptr [r9+128]
    movdqu  xmm15, xmmword ptr [r9+144]
    mov     rbx, qword ptr [r9+160]
    mov     rbp, qword ptr [r9+168]
    mov     rsi, qword ptr [r9+176]
    mov     rdi, qword ptr [r9+184]
    mov     r12, qword ptr [r9+192]
    mov     r13, qword ptr [r9+200]
    mov     r14, qword ptr [r9+208]
    mov     r15, qword ptr [r9+216]

    call    rax                           ; thunk(ctx), which calls BLAS

    ; record what the registers hold now
    mov     rax, qword ptr [rsp+32]       ; out
    movdqu  xmmword ptr [rax+0], xmm6
    movdqu  xmmword ptr [rax+16], xmm7
    movdqu  xmmword ptr [rax+32], xmm8
    movdqu  xmmword ptr [rax+48], xmm9
    movdqu  xmmword ptr [rax+64], xmm10
    movdqu  xmmword ptr [rax+80], xmm11
    movdqu  xmmword ptr [rax+96], xmm12
    movdqu  xmmword ptr [rax+112], xmm13
    movdqu  xmmword ptr [rax+128], xmm14
    movdqu  xmmword ptr [rax+144], xmm15
    mov     qword ptr [rax+160], rbx
    mov     qword ptr [rax+168], rbp
    mov     qword ptr [rax+176], rsi
    mov     qword ptr [rax+184], rdi
    mov     qword ptr [rax+192], r12
    mov     qword ptr [rax+200], r13
    mov     qword ptr [rax+208], r14
    mov     qword ptr [rax+216], r15
    stmxcsr dword ptr [rax+224]

    ; restore the caller's registers
    movdqa  xmm6, xmmword ptr [rsp+48]
    movdqa  xmm7, xmmword ptr [rsp+64]
    movdqa  xmm8, xmmword ptr [rsp+80]
    movdqa  xmm9, xmmword ptr [rsp+96]
    movdqa  xmm10, xmmword ptr [rsp+112]
    movdqa  xmm11, xmmword ptr [rsp+128]
    movdqa  xmm12, xmmword ptr [rsp+144]
    movdqa  xmm13, xmmword ptr [rsp+160]
    movdqa  xmm14, xmmword ptr [rsp+176]
    movdqa  xmm15, xmmword ptr [rsp+192]
    add     rsp, 216
    pop     r15
    pop     r14
    pop     r13
    pop     r12
    pop     rdi
    pop     rsi
    pop     rbp
    pop     rbx
    ret
hipo_check_call ENDP

END
