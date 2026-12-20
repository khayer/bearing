# runsheets/ -- dated command records

Each file is the record of one set of commands as they were run on the cluster
on the date in its name. They are provenance, not part of the pipeline: nothing
in workflow/Snakefile, the tests or the documented commands calls them.

They were written to be pasted block by block from the REPOSITORY ROOT (or from
workflow/, as each header says) and were moved here from the root on 2026-12-19
without changing their text. Paths inside them are therefore still relative to
where they were run, not to this folder. v1p_figure_commands_2026-11-29.sh
locates itself with BASH_SOURCE and has to be copied back to the root to be
run again.

Two of them refer to another by name:
s29_matching_variants_runsheet_2026-12-13.sh -> indep_full_run_runsheet_2026-12-09.sh,
genomewide_swap_null_runsheet_2026-12-09.sh -> swap_null_runsheet_2026-12-09.sh.
