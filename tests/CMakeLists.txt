enable_testing()

# Configure the interactive helper scripts (run.sh, run_r.sh, run_nr.sh,
# compare.sh) so their @PROJECT_BINARY_DIR@ placeholder resolves to this
# build tree, and they can be used standalone from the build directory.
configure_file(${CMAKE_SOURCE_DIR}/scripts/run.sh
                ${PROJECT_BINARY_DIR}/scripts/run.sh @ONLY)
configure_file(${CMAKE_SOURCE_DIR}/scripts/run_r.sh
                ${PROJECT_BINARY_DIR}/scripts/run_r.sh @ONLY)
configure_file(${CMAKE_SOURCE_DIR}/scripts/run_nr.sh
                ${PROJECT_BINARY_DIR}/scripts/run_nr.sh @ONLY)
configure_file(${CMAKE_SOURCE_DIR}/scripts/compare.sh
                ${PROJECT_BINARY_DIR}/scripts/compare.sh @ONLY)
file(COPY ${CMAKE_SOURCE_DIR}/scripts/fldiff.pl
     DESTINATION ${PROJECT_BINARY_DIR}/scripts)
file(COPY ${CMAKE_SOURCE_DIR}/scripts/extract.sh
     DESTINATION ${PROJECT_BINARY_DIR}/scripts)

# Each test is run in its own working directory: the Fortran binaries
# unconditionally write fixed relative filenames (INPUT_FILE, INP_COPY,
# ONCVPSPPSML) in the current directory (see m_psmlout.f90 and the
# oncvpsp*.F90 main programs), so tests running in a shared directory
# clobber each other's files under parallel ctest (-j).
set(oncvpspsr_tests
    "03_Li" "07_N" "07_N_dl" "08_O" "14_Si"
    "14_Si_st" "14_Si_UPF" "17_Cl" "19_K"
    "19_K_st" "20_Ca" "22_Ti" "29_Cu" "32_Ge"
    "34_Se" "38_Sr_lxc" "40_Zr" "56_Ba" "57_La"
    "60_Nd_GHOST" "73_Ta" "79_Au_lxc" "83_Bi"
)
foreach(test_name ${oncvpspsr_tests})
    set(test_dat "${CMAKE_SOURCE_DIR}/tests/data/${test_name}.dat")
    set(test_out "${CMAKE_SOURCE_DIR}/tests/data/${test_name}.out")
    set(ref_out "${CMAKE_SOURCE_DIR}/tests/refs/${test_name}.out")
    set(diff_out "${CMAKE_SOURCE_DIR}/tests/data/${test_name}.diff")
    set(test_run_dir "${CMAKE_CURRENT_BINARY_DIR}/run/${test_name}")
    file(MAKE_DIRECTORY ${test_run_dir})
    add_test(
        NAME ${test_name}
        COMMAND bash -c "
            TEMP1=${test_name}.tmp1
            TEMP2=${test_name}.tmp2
            $<TARGET_FILE:oncvpspsr> < ${test_dat} > ${test_out}
            if [ \$? -ne 0 ]; then
                echo 'oncvpspsr execution failed'
                exit 1
            fi
            awk 'BEGIN{out=0}; {if(out == 1) {print}};\
                /ATOM AND REFERENCE CONFIGURATION/{out=1}' ${ref_out} | \
                sed -e /pspd/s/^/-/ | sed -e /date/s/^/-/ >$TEMP1
            awk 'BEGIN{out=0}; {if(out == 1) {print}};\
                /ATOM AND REFERENCE CONFIGURATION/{out=1}' ${test_out} | \
                sed -e /pspd/s/^/-/ | sed -e /date/s/^/-/ >$TEMP2
            perl ${CMAKE_SOURCE_DIR}/scripts/fldiff.pl -easy $TEMP1 $TEMP2 > ${diff_out}
            rm -f $TEMP1 $TEMP2
            grep -E 'Summary  : no significant difference|Summary  : different lines=\\s*[0-9]+ , max abs_diff= -?0\\.000e[\\+\\-]00 \\(.*\\), max rel_diff= -?0\\.000e[\\+\\-]00 \\(.*\\)' ${diff_out}
            success=\$?
            cat ${diff_out}
            exit \$success
        "
        WORKING_DIRECTORY ${test_run_dir}
    )
    set_property(TEST ${test_name} PROPERTY LABEL "sr")
endforeach(test_name)

# fldiff.pl compares numbers only: values inside quoted XML attributes,
# such as the cutoff hints, count as text and never fail it. Compare the
# three cutoff_hint_* attributes of the PSML output with the reference
# literally. The test that inserts it sets PSML_REF and PSML_OUT (bash).
set(psml_hint_check "
            hints_ref=\$(grep -o 'cutoff_hint_[a-z]*=\"[0-9]*\"' \"\$PSML_REF\")
            hints_out=\$(grep -o 'cutoff_hint_[a-z]*=\"[0-9]*\"' \"\$PSML_OUT\")
            if [ -z \"\$hints_ref\" ] || [ \"\$hints_ref\" != \"\$hints_out\" ]; then
                echo; echo 'PSML cutoff hints differ from the reference:'
                echo \"  ref: \$(echo \$hints_ref)\"
                echo \"  out: \$(echo \$hints_out)\"
                exit 1
            fi
")

set(oncvpspr_tests
    "52_Te" "74_W" "80_Hg"
)
foreach(test_name ${oncvpspr_tests})
    set(test_dat "${CMAKE_SOURCE_DIR}/tests/data/${test_name}.dat")
    set(test_out "${CMAKE_SOURCE_DIR}/tests/data/${test_name}_r.out")
    set(ref_out "${CMAKE_SOURCE_DIR}/tests/refs/${test_name}_r.out")
    set(diff_out "${CMAKE_SOURCE_DIR}/tests/data/${test_name}_r.diff")
    set(test_run_dir "${CMAKE_CURRENT_BINARY_DIR}/run/${test_name}_r")
    file(MAKE_DIRECTORY ${test_run_dir})

    # 80_Hg additionally gets its PSML output checked against a reference
    # PSML file, exercising the relativistic PSML code path end to end.
    # fldiff.pl -easy (same tool and pass criteria as the .out comparison
    # above) tolerates the uuid/date attributes that differ on every run,
    # while still catching real content/structural differences -- this is
    # the same approach scripts/compare_psml.sh already uses.
    set(psml_check "")
    if(test_name STREQUAL "80_Hg")
        set(psml_ref "${CMAKE_SOURCE_DIR}/tests/refs/80_Hg_r.oncvpsp.psml")
        set(psml_out "${CMAKE_SOURCE_DIR}/tests/data/80_Hg_r.oncvpsp.psml")
        set(psml_diff_out "${CMAKE_SOURCE_DIR}/tests/data/80_Hg_r.oncvpsp.diff")
        set(psml_check "
            mv ONCVPSPPSML ${psml_out}
            if [ \$? -ne 0 ]; then
                echo '80_Hg_r PSML output missing'
                exit 1
            fi
            perl ${CMAKE_SOURCE_DIR}/scripts/fldiff.pl -easy ${psml_ref} ${psml_out} > ${psml_diff_out}
            grep -E 'Summary  : no significant difference|Summary  : different lines=\\s*[0-9]+ , max abs_diff= -?0\\.000e[\\+\\-]00 \\(.*\\), max rel_diff= -?0\\.000e[\\+\\-]00 \\(.*\\)' ${psml_diff_out}
            psml_success=\$?
            cat ${psml_diff_out}
            if [ \$psml_success -ne 0 ]; then
                exit \$psml_success
            fi
            PSML_REF=${psml_ref}
            PSML_OUT=${psml_out}
            ${psml_hint_check}
            exit 0
        ")
    endif()

    add_test(
        NAME ${test_name}
        COMMAND bash -c "
            TEMP1=${test_name}.tmp1
            TEMP2=${test_name}.tmp2
            $<TARGET_FILE:oncvpspr> < ${test_dat} > ${test_out}
            if [ \$? -ne 0 ]; then
                echo 'oncvpspr execution failed'
                exit 1
            fi
            awk 'BEGIN{out=0}; {if(out == 1) {print}};\
                /ATOM AND REFERENCE CONFIGURATION/{out=1}' ${ref_out} | \
                sed -e /pspd/s/^/-/ | sed -e /date/s/^/-/ >$TEMP1
            awk 'BEGIN{out=0}; {if(out == 1) {print}};\
                /ATOM AND REFERENCE CONFIGURATION/{out=1}' ${test_out} | \
                sed -e /pspd/s/^/-/ | sed -e /date/s/^/-/ >$TEMP2
            perl ${CMAKE_SOURCE_DIR}/scripts/fldiff.pl -easy $TEMP1 $TEMP2 > ${diff_out}
            rm -f $TEMP1 $TEMP2
            grep -E 'Summary  : no significant difference|Summary  : different lines=\\s*[0-9]+ , max abs_diff= -?0\\.000e[\\+\\-]00 \\(.*\\), max rel_diff= -?0\\.000e[\\+\\-]00 \\(.*\\)' ${diff_out}
            success=\$?
            cat ${diff_out}
            if [ \$success -ne 0 ]; then
                exit \$success
            fi
            ${psml_check}
        "
        WORKING_DIRECTORY ${test_run_dir}
    )
    set_property(TEST ${test_name} PROPERTY LABEL "r")
endforeach(test_name)

###########################################################
# TOML input path: the same cases driven through -t instead of stdin.
# The .out echoes the parsed values in oncvpsp's own format, so the
# stdin references apply unchanged.  For the PSML comparison the
# <input-file> element (a verbatim echo of the input: TOML here, legacy
# text in the reference) is removed from both sides before fldiff.pl;
# everything else must match exactly as for the stdin-driven 80_Hg case.
###########################################################
if(ONCVPSP_WITH_TOML)
    set(oncvpspsr_toml_tests "14_Si")
    foreach(test_name ${oncvpspsr_toml_tests})
        set(test_toml "${CMAKE_SOURCE_DIR}/tests/data/${test_name}.toml")
        set(test_out "${CMAKE_SOURCE_DIR}/tests/data/${test_name}_toml.out")
        set(ref_out "${CMAKE_SOURCE_DIR}/tests/refs/${test_name}.out")
        set(diff_out "${CMAKE_SOURCE_DIR}/tests/data/${test_name}_toml.diff")
        set(test_run_dir "${CMAKE_CURRENT_BINARY_DIR}/run/${test_name}_toml")
        file(MAKE_DIRECTORY ${test_run_dir})
        add_test(
            NAME ${test_name}_toml
            COMMAND bash -c "
                TEMP1=${test_name}_toml.tmp1
                TEMP2=${test_name}_toml.tmp2
                $<TARGET_FILE:oncvpspsr> -t ${test_toml} > ${test_out}
                if [ \$? -ne 0 ]; then
                    echo 'oncvpspsr execution failed'
                    exit 1
                fi
                awk 'BEGIN{out=0}; {if(out == 1) {print}};\
                    /ATOM AND REFERENCE CONFIGURATION/{out=1}' ${ref_out} | \
                    sed -e /pspd/s/^/-/ | sed -e /date/s/^/-/ >$TEMP1
                awk 'BEGIN{out=0}; {if(out == 1) {print}};\
                    /ATOM AND REFERENCE CONFIGURATION/{out=1}' ${test_out} | \
                    sed -e /pspd/s/^/-/ | sed -e /date/s/^/-/ >$TEMP2
                perl ${CMAKE_SOURCE_DIR}/scripts/fldiff.pl -easy $TEMP1 $TEMP2 > ${diff_out}
                rm -f $TEMP1 $TEMP2
                grep -E 'Summary  : no significant difference|Summary  : different lines=\\s*[0-9]+ , max abs_diff= -?0\\.000e[\\+\\-]00 \\(.*\\), max rel_diff= -?0\\.000e[\\+\\-]00 \\(.*\\)' ${diff_out}
                success=\$?
                cat ${diff_out}
                exit \$success
            "
            WORKING_DIRECTORY ${test_run_dir}
        )
        set_property(TEST ${test_name}_toml PROPERTY LABELS "sr;toml")
    endforeach(test_name)

    set(oncvpspr_toml_tests "80_Hg")
    foreach(test_name ${oncvpspr_toml_tests})
        set(test_toml "${CMAKE_SOURCE_DIR}/tests/data/${test_name}.toml")
        set(test_out "${CMAKE_SOURCE_DIR}/tests/data/${test_name}_toml_r.out")
        set(ref_out "${CMAKE_SOURCE_DIR}/tests/refs/${test_name}_r.out")
        set(diff_out "${CMAKE_SOURCE_DIR}/tests/data/${test_name}_toml_r.diff")
        set(psml_ref "${CMAKE_SOURCE_DIR}/tests/refs/${test_name}_r.oncvpsp.psml")
        set(psml_out "${CMAKE_SOURCE_DIR}/tests/data/${test_name}_toml_r.oncvpsp.psml")
        set(psml_diff_out "${CMAKE_SOURCE_DIR}/tests/data/${test_name}_toml_r.oncvpsp.diff")
        set(test_run_dir "${CMAKE_CURRENT_BINARY_DIR}/run/${test_name}_toml_r")
        file(MAKE_DIRECTORY ${test_run_dir})
        add_test(
            NAME ${test_name}_toml
            COMMAND bash -c "
                TEMP1=${test_name}_toml.tmp1
                TEMP2=${test_name}_toml.tmp2
                $<TARGET_FILE:oncvpspr> -t ${test_toml} > ${test_out}
                if [ \$? -ne 0 ]; then
                    echo 'oncvpspr execution failed'
                    exit 1
                fi
                awk 'BEGIN{out=0}; {if(out == 1) {print}};\
                    /ATOM AND REFERENCE CONFIGURATION/{out=1}' ${ref_out} | \
                    sed -e /pspd/s/^/-/ | sed -e /date/s/^/-/ >$TEMP1
                awk 'BEGIN{out=0}; {if(out == 1) {print}};\
                    /ATOM AND REFERENCE CONFIGURATION/{out=1}' ${test_out} | \
                    sed -e /pspd/s/^/-/ | sed -e /date/s/^/-/ >$TEMP2
                perl ${CMAKE_SOURCE_DIR}/scripts/fldiff.pl -easy $TEMP1 $TEMP2 > ${diff_out}
                grep -E 'Summary  : no significant difference|Summary  : different lines=\\s*[0-9]+ , max abs_diff= -?0\\.000e[\\+\\-]00 \\(.*\\), max rel_diff= -?0\\.000e[\\+\\-]00 \\(.*\\)' ${diff_out}
                success=\$?
                cat ${diff_out}
                if [ \$success -ne 0 ]; then
                    rm -f $TEMP1 $TEMP2
                    exit \$success
                fi
                mv ONCVPSPPSML ${psml_out}
                if [ \$? -ne 0 ]; then
                    echo '${test_name}_toml PSML output missing'
                    exit 1
                fi
                sed -e '/<input-file/,/<\\/input-file>/d' ${psml_ref} >$TEMP1
                sed -e '/<input-file/,/<\\/input-file>/d' ${psml_out} >$TEMP2
                perl ${CMAKE_SOURCE_DIR}/scripts/fldiff.pl -easy $TEMP1 $TEMP2 > ${psml_diff_out}
                rm -f $TEMP1 $TEMP2
                grep -E 'Summary  : no significant difference|Summary  : different lines=\\s*[0-9]+ , max abs_diff= -?0\\.000e[\\+\\-]00 \\(.*\\), max rel_diff= -?0\\.000e[\\+\\-]00 \\(.*\\)' ${psml_diff_out}
                psml_success=\$?
                cat ${psml_diff_out}
                if [ \$psml_success -ne 0 ]; then
                    exit \$psml_success
                fi
                PSML_REF=${psml_ref}
                PSML_OUT=${psml_out}
                ${psml_hint_check}
                exit 0
            "
            WORKING_DIRECTORY ${test_run_dir}
        )
        set_property(TEST ${test_name}_toml PROPERTY LABELS "r;toml")
    endforeach(test_name)
endif()
