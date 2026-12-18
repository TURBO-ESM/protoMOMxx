function(add_amrex_to_protomom_target)
  foreach(PROTOMOM_TARGET IN LISTS ARGN)
    add_mom_test("${PROTOMOM_TARGET}")
  endforeach()
endfunction()

function(add_amrex_to_protomom_target PROTOMOM_TARGET)
  if(PROTOMOM_CUDA)
    # set_cpp_sources_to_cuda_language() alone leaves CUDA_ARCHITECTURES at
    # CMake's own default (compute_52), while AMReX itself targets whatever
    # GPU it was actually built for (e.g. compute_80). Device-linking objects
    # built for mismatched architectures fails opaquely in nvlink ("unexpected
    # data in module_ids"), so use the full helper -- the same one AMReX's own
    # AMReXTargetHelpers.cmake uses for its own CUDA targets -- to keep this
    # target's architecture in lockstep with AMReX's.
    setup_target_for_cuda_compilation(${PROTOMOM_TARGET})

    # A non-executable target that links other in-project CUDA-separable
    # targets can end up with CUDA_RESOLVE_DEVICE_SYMBOLS defaulting ON, which
    # makes CMake perform a premature, partial device link and embed the
    # resulting (already-resolved) cmake_device_link.o inside this target's
    # own static archive. When that archive later reaches the real device
    # link at the final executable, mixing its pre-resolved device code with
    # other targets' raw relocatable device objects corrupts nvlink's
    # module-id table ("unexpected data in module_ids"). Only the final link
    # unit (the executable) should resolve device symbols.
    get_target_property(_protomom_target_type ${PROTOMOM_TARGET} TYPE)
    if(NOT _protomom_target_type STREQUAL "EXECUTABLE")
      set_target_properties(${PROTOMOM_TARGET} PROPERTIES CUDA_RESOLVE_DEVICE_SYMBOLS OFF)
    endif()
  endif()
  target_link_libraries(${PROTOMOM_TARGET} PUBLIC AMReX::amrex)
endfunction()
