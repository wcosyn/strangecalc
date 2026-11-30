# SPDX-License-Identifier: GPL-2.0-or-later
# WebAssembly module strangecalc.js/.wasm/.data (configure with emcmake; see wasm/README.md).
# STRANGECALC_WASM_SHARE is a directory that is packed into the virtual file system as /share (models and the data files
# listed in wasm/data-files.txt; wasm/build-web.sh prepares it).
if(NOT EMSCRIPTEN)
  message(FATAL_ERROR "STRANGECALC_BUILD_WASM needs Emscripten (use emcmake cmake ...)")
endif()
if(STRANGECALC_WITH_ROOT)
  message(FATAL_ERROR "The WebAssembly module needs -DSTRANGECALC_WITH_ROOT=OFF")
endif()
set(STRANGECALC_WASM_SHARE "" CACHE PATH "Directory packed into the module as /share")

add_executable(strangecalc_wasm src/sc_wasm.cpp)
set_target_properties(strangecalc_wasm PROPERTIES OUTPUT_NAME strangecalc SUFFIX ".js")
target_include_directories(strangecalc_wasm PRIVATE ${CMAKE_SOURCE_DIR}/core)
target_link_libraries(strangecalc_wasm PRIVATE Strangecalc::Strangecalc)
target_link_options(strangecalc_wasm PRIVATE
  --no-entry
  -sMODULARIZE=1 -sEXPORT_NAME=createStrangeCalc
  -sENVIRONMENT=web,worker,node
  -sALLOW_MEMORY_GROWTH=1 -sSTACK_SIZE=8388608
  # exit() (the library's error exit) must run the atexit handlers: stdout_capture.h replays the captured library message on stderr there
  -sEXIT_RUNTIME=1
  "-sEXPORTED_FUNCTIONS=_sc_model_new,_sc_calculate,_sc_model_free,_malloc,_free"
  "-sEXPORTED_RUNTIME_METHODS=ccall,cwrap,ENV,FS,HEAPF64,UTF8ToString,stringToUTF8,lengthBytesUTF8")
if(STRANGECALC_WASM_SHARE)
  target_link_options(strangecalc_wasm PRIVATE "--preload-file" "${STRANGECALC_WASM_SHARE}@/share")
endif()
