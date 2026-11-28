# How the Python tests were ported

Every test function of the Python package `rd-usr` 1.1.0 (`tests/unit/test_*.py`, 126
functions) and its Rust counterpart. Names drop the `test_` prefix and otherwise stay
the same sentences; parametrised tests use `rstest` cases. A test that checks a guard
the Rust types make unnecessary is not ported, and the reason is given. The Python
doctests are the doc examples of the same items (`cargo test --doc`).

Two behaviours of `read_moment_table` differ from the Python package on purpose, as
its doc comment says: blank lines are skipped rather than reported as rows of 0
fields, and a negative conformer id is refused, as ids are `usize`.

New tests without a Python counterpart are marked "New in the port" in their doc
comments; `tests/reference.rs` compares with the Python package's own output.


## `test_chem.py`

| Python | Rust |
|---|---|
| `test_the_usrcat_smarts_name_four_types_in_block_order` | `tests/chem.rs`: `the_usrcat_smarts_name_four_types_in_block_order` |
| `test_the_usrcat_smarts_cannot_be_changed` | Not ported: `USRCAT_SMARTS` is a `const` array; assigning to it does not compile. |
| `test_explicit_hydrogens_do_not_make_acids_and_amides_acceptors` | `tests/chem.rs`: `explicit_hydrogens_do_not_make_acids_and_amides_acceptors` |
| `test_explicit_h_subsets_index_the_molecule_with_its_hydrogens` | `tests/chem.rs`: `explicit_h_subsets_index_the_molecule_with_its_hydrogens` |
| `test_custom_smarts_type_the_atoms` | `tests/chem.rs`: `custom_smarts_type_the_atoms` |
| `test_an_invalid_smarts_is_refused` | `tests/chem.rs`: `an_invalid_smarts_is_refused` |
| `test_the_default_queries_are_compiled_once` | `tests/chem.rs`: `the_default_queries_are_compiled_once` |
| `test_custom_smarts_are_compiled_once` | Not ported: no global cache. Custom SMARTS are compiled once into `AtomTypes` by the caller and borrowed for every molecule (`get_usrcat_moment_table(mols, &options, &types)`). |
| `test_a_heavy_atom_molecule_is_typed_without_removing_hs` | `src/chem.rs`: `a_heavy_atom_molecule_is_typed_without_removing_hs` (unit test: counts hydrogen removals with a test-only counter instead of monkeypatching `RemoveHs`) |
| `test_a_molecule_with_hs_is_typed_after_one_removal` | `src/chem.rs`: `a_molecule_with_hs_is_typed_after_one_removal` (unit test, as above) |

## `test_cli.py`

| Python | Rust |
|---|---|
| `test_bare_usr_shows_help_and_exits_two` | `tests/cli.rs`: `bare_usr_shows_help_and_exits_two` |
| `test_the_version_is_the_packages_own` | `tests/cli.rs`: `the_version_is_the_packages_own` |
| `test_generate_writes_a_row_per_record_of_a_2d_file` | `tests/cli.rs`: `generate_writes_a_row_per_record_of_a_2d_file` |
| `test_generate_writes_to_stdout_without_out` | `tests/cli.rs`: `generate_writes_to_stdout_without_out` |
| `test_generate_with_explicit_h_writes_different_moments` | `tests/cli.rs`: `generate_with_explicit_h_writes_different_moments` |
| `test_generate_skips_an_unreadable_record_with_a_warning` | `tests/cli.rs`: `generate_skips_an_unreadable_record_with_a_warning` |
| `test_generate_refuses_a_file_that_is_not_an_sd_file` | `tests/cli.rs`: `generate_refuses_a_file_that_is_not_an_sd_file` |
| `test_generate_refuses_a_missing_file` | `tests/cli.rs`: `generate_refuses_a_missing_file` |
| `test_generate_refuses_an_output_in_a_missing_directory` | `tests/cli.rs`: `generate_refuses_an_output_in_a_missing_directory` |
| `test_verbose_logs_progress_on_stderr` | `tests/cli.rs`: `verbose_logs_progress_on_stderr` |
| `test_search_finds_each_query_first_in_its_own_database` | `tests/cli.rs`: `search_finds_each_query_first_in_its_own_database` |
| `test_search_keeps_every_hit_best_first_without_top` | `tests/cli.rs`: `search_keeps_every_hit_best_first_without_top` |
| `test_search_accepts_a_moments_csv_as_the_query` | `tests/cli.rs`: `search_accepts_a_moments_csv_as_the_query` |
| `test_search_with_explicit_h_matches_a_database_generated_with_it` | `tests/cli.rs`: `search_with_explicit_h_matches_a_database_generated_with_it` |
| `test_search_refuses_a_database_that_is_not_a_moments_csv` | `tests/cli.rs`: `search_refuses_a_database_that_is_not_a_moments_csv` |
| `test_search_refuses_a_top_below_one` | `tests/cli.rs`: `search_refuses_a_top_below_one` |
| `test_a_closed_pipe_exits_zero` | `tests/cli.rs`: `a_closed_pipe_exits_zero` (spawns the binary on the ChEMBL database and closes the pipe early) |
| `test_usr_search_refuses_a_usrcat_database` | `tests/cli.rs`: `usr_search_refuses_a_usrcat_database` |
| `test_bare_usrcat_shows_help_and_exits_two` | `tests/cli.rs`: `bare_usrcat_shows_help_and_exits_two` |
| `test_the_usrcat_version_is_the_packages_own` | `tests/cli.rs`: `the_usrcat_version_is_the_packages_own` |
| `test_usrcat_generate_writes_sixty_moments_per_record` | `tests/cli.rs`: `usrcat_generate_writes_sixty_moments_per_record` |
| `test_usrcat_generate_with_explicit_h_writes_different_moments` | `tests/cli.rs`: `generate_with_explicit_h_writes_different_moments::case_2_usrcat` |
| `test_usrcat_search_finds_each_query_first_in_its_own_database` | `tests/cli.rs`: `usrcat_search_finds_each_query_first_in_its_own_database` |
| `test_usrcat_search_with_shape_only_weights_scores_as_usr` | `tests/cli.rs`: `usrcat_search_with_shape_only_weights_scores_as_usr` |
| `test_usrcat_search_weights_change_the_scores` | `tests/cli.rs`: `usrcat_search_weights_change_the_scores` |
| `test_usrcat_search_refuses_invalid_weights` | `tests/cli.rs`: `usrcat_search_refuses_invalid_weights` |
| `test_usrcat_search_refuses_a_usr_database` | `tests/cli.rs`: `usrcat_search_refuses_a_usr_database` |
| `test_usrcat_search_of_a_custom_database_needs_a_csv_query` | `tests/cli.rs`: `usrcat_search_of_a_custom_database_needs_a_csv_query` |
| `test_usrcat_search_with_explicit_h_matches_a_database_generated_with_it` | `tests/cli.rs`: `search_with_explicit_h_matches_a_database_generated_with_it::case_2_usrcat` |
| `test_usrcat_verbose_logs_progress_on_stderr` | `tests/cli.rs`: `verbose_logs_progress_on_stderr::case_2_usrcat` |
| `test_usrcat_search_refuses_malformed_weights` | `tests/cli.rs`: `usrcat_search_refuses_invalid_weights`, cases 4 to 8 (`empty`, `trailing_comma`, `nan`, `infinite`, `negative`) |
| `test_usrcat_search_weights_may_hold_spaces` | `tests/cli.rs`: `usrcat_search_weights_may_hold_spaces` |
| `test_usrcat_search_checks_weights_before_reading_an_sd_query` | `tests/cli.rs`: `usrcat_search_checks_weights_before_reading_an_sd_query` (an unreadable SD query that would warn if read, instead of a monkeypatched `read_molecules`) |

## `test_io.py`

| Python | Rust |
|---|---|
| `test_the_molecules_of_an_sd_file_are_read_in_order` | `tests/io.rs`: `the_molecules_of_an_sd_file_are_read_in_order` |
| `test_hydrogen_atoms_are_kept_on_request` | `tests/io.rs`: `hydrogen_atoms_are_kept_on_request` |
| `test_an_sd_file_name_is_matched_without_regard_to_case` | `tests/io.rs`: `an_sd_file_name_is_matched_without_regard_to_case` |
| `test_a_gzipped_sd_file_reads_as_the_plain_one` | `tests/io.rs`: `a_gzipped_sd_file_reads_as_the_plain_one` (compares moment tables instead of Mol blocks) |
| `test_an_unreadable_record_is_skipped_with_a_warning` | `tests/io.rs`: `an_unreadable_record_is_skipped_with_a_warning` |
| `test_a_file_that_is_not_an_sd_file_is_refused_before_reading` | `tests/io.rs`: `a_file_that_is_not_an_sd_file_is_refused_before_reading` |
| `test_a_missing_file_is_refused_before_reading` | `tests/io.rs`: `a_missing_file_is_refused_before_reading` |
| `test_a_moment_table_survives_a_round_trip_exactly` | `tests/io.rs`: `a_moment_table_survives_a_round_trip_exactly` |
| `test_a_moment_table_is_written_with_its_header` | `tests/io.rs`: `a_moment_table_is_written_with_its_header` |
| `test_an_empty_moments_csv_reads_as_an_empty_table` | `tests/io.rs`: `an_empty_moments_csv_reads_as_an_empty_table` |
| `test_a_malformed_moments_csv_is_refused` | `tests/io.rs`: `a_malformed_moments_csv_is_refused` |
| `test_hits_are_written_in_order_with_their_header` | `tests/io.rs`: `hits_are_written_in_order_with_their_header` |
| `test_the_moment_header_names_every_moment` | `tests/io.rs`: `the_moment_header_names_every_moment` |
| `test_a_moment_header_of_another_number_is_refused` | `tests/io.rs`: `a_moment_header_of_another_number_is_refused` |
| `test_an_empty_usrcat_csv_reads_as_an_empty_table_of_sixty_moments` | `tests/io.rs`: `an_empty_usrcat_csv_reads_as_an_empty_table_of_sixty_moments` |

## `test_moments.py`

| Python | Rust |
|---|---|
| `test_three_collinear_atoms_have_the_hand_derived_moments` | `tests/moments.rs`: `three_collinear_atoms_have_the_hand_derived_moments` |
| `test_a_regular_tetrahedron_has_an_undefined_centroid_skewness` | `tests/moments.rs`: `a_regular_tetrahedron_has_an_undefined_centroid_skewness` |
| `test_a_single_atom_has_zero_distances_and_undefined_skewness` | `tests/moments.rs`: `a_single_atom_has_zero_distances_and_undefined_skewness` |
| `test_moments_of_random_conformers_agree_with_the_formula` | `tests/moments.rs`: `moments_of_random_conformers_agree_with_the_formula` |
| `test_a_tie_between_reference_atoms_goes_to_the_lower_index` | `tests/moments.rs`: `a_tie_between_reference_atoms_goes_to_the_lower_index` |
| `test_coordinates_in_another_shape_are_refused` | Not ported (6 cases): a conformer is `&[[f64; 3]]`, so coordinates of another shape do not compile. |
| `test_moments_are_invariant_under_rotation_and_translation` | `tests/moments.rs`: `moments_are_invariant_under_rotation_and_translation` (seeded random points and a seeded unit quaternion) |
| `test_seeded_conformer_generation_gives_the_same_moments` | `tests/molecule.rs`: `seeded_conformer_generation_gives_the_same_moments` |
| `test_hydrogens_are_removed_unless_explicit_h_is_set` | `tests/molecule.rs`: `hydrogens_are_removed_unless_explicit_h_is_set` |
| `test_a_molecule_without_conformers_has_no_rows` | `tests/molecule.rs`: `a_molecule_without_conformers_has_no_rows` |
| `test_explicit_h_on_and_off_both_give_a_row_per_record_and_differ` | `tests/molecule.rs`: `explicit_h_on_and_off_both_give_a_row_per_record_and_differ` |
| `test_a_table_names_rows_by_title_and_conformer` | `tests/molecule.rs`: `a_table_names_rows_by_title_and_conformer` |
| `test_a_table_reads_the_title_from_the_named_property` | `tests/molecule.rs`: `a_table_reads_the_title_from_the_named_property` |
| `test_a_molecule_without_conformers_is_skipped_with_a_warning` | `tests/molecule.rs`: `a_molecule_without_conformers_is_skipped_with_a_warning` |
| `test_a_molecule_without_atoms_is_skipped_with_a_warning` | `tests/molecule.rs`: `a_molecule_without_atoms_is_skipped_with_a_warning` |
| `test_coordinates_of_zero_atoms_are_refused` | `tests/moments.rs`: `coordinates_of_zero_atoms_are_refused` |
| `test_no_molecules_give_an_empty_table` | `tests/molecule.rs`: `no_molecules_give_an_empty_table` |
| `test_a_table_whose_columns_differ_in_length_is_refused` | `tests/moments.rs`: `a_table_whose_columns_differ_in_length_is_refused` (rows are pushed whole: a row of the wrong width) |
| `test_a_one_atom_subset_has_its_distances_as_means_and_zero_spread` | `tests/moments.rs`: `a_one_atom_subset_has_its_distances_as_means_and_zero_spread` |
| `test_a_two_atom_subset_has_the_hand_derived_moments` | `tests/moments.rs`: `a_two_atom_subset_has_the_hand_derived_moments` |
| `test_an_empty_subset_has_twelve_zero_moments` | `tests/moments.rs`: `an_empty_subset_has_twelve_zero_moments` |
| `test_the_first_usrcat_block_is_the_usr_moments` | `tests/moments.rs`: `the_first_usrcat_block_is_the_usr_moments` |
| `test_usrcat_moments_of_random_conformers_agree_with_the_formula` | `tests/moments.rs`: `usrcat_moments_of_random_conformers_agree_with_the_formula` |
| `test_a_subset_with_an_invalid_index_is_refused` | `tests/moments.rs`: `a_subset_with_an_invalid_index_is_refused` |
| `test_usrcat_moments_agree_with_rdkit` | `tests/reference.rs`: `moments_agree_with_the_python_package` (10 cases): against the Python package's moments, which its own test checks against RDKit's `GetUSRCAT`. |
| `test_usrcat_moments_have_a_row_per_conformer_and_the_usr_moments_first` | `tests/molecule.rs`: `usrcat_moments_have_a_row_per_conformer_and_the_usr_moments_first` |
| `test_custom_subsets_and_smarts_give_a_block_each` | `tests/molecule.rs`: `custom_subsets_and_smarts_give_a_block_each` |
| `test_explicit_h_moments_use_the_coordinates_with_hydrogens` | `tests/molecule.rs`: `explicit_h_moments_use_the_coordinates_with_hydrogens` |
| `test_subsets_and_smarts_together_are_refused` | Not ported: `Typing` is an enum, so subsets and SMARTS together cannot be written. |
| `test_a_molecule_without_conformers_has_no_usrcat_rows` | `tests/molecule.rs`: `a_molecule_without_conformers_has_no_usrcat_rows` |
| `test_a_usrcat_table_skips_molecules_without_conformers_or_atoms` | `tests/molecule.rs`: `a_usrcat_table_skips_molecules_without_conformers_or_atoms` |
| `test_a_usrcat_table_has_a_block_per_custom_smarts` | `tests/molecule.rs`: `a_usrcat_table_has_a_block_per_custom_smarts` |
| `test_no_molecules_give_an_empty_usrcat_table` | `tests/molecule.rs`: `no_molecules_give_an_empty_usrcat_table` |
| `test_an_invalid_smarts_is_refused_before_any_molecule_is_read` | `tests/molecule.rs`: `an_invalid_smarts_is_refused_before_any_molecule_is_read` |
| `test_a_table_accepts_any_positive_multiple_of_twelve_moments` | `tests/moments.rs`: `a_table_accepts_any_positive_multiple_of_twelve_moments` |
| `test_a_table_refuses_other_numbers_of_moments` | `tests/moments.rs`: `a_table_refuses_other_numbers_of_moments` |
| `test_a_boolean_atom_index_is_refused` | Not ported (2 cases): indices are `usize`, which has no booleans. |
| `test_zero_conformers_give_zero_usrcat_rows` | Not ported: the functions take one conformer, so zero conformers are an empty iterator; the molecule case is `a_molecule_without_conformers_has_no_usrcat_rows`. |
| `test_a_single_atom_has_a_usr_block_and_a_zero_feature_block` | `tests/moments.rs`: `a_single_atom_has_a_usr_block_and_a_zero_feature_block` |
| `test_no_subsets_give_the_usr_moments_alone` | `tests/moments.rs`: `no_subsets_give_the_usr_moments_alone` |
| `test_invalid_subsets_are_refused_without_conformers` | `tests/molecule.rs`: `invalid_subsets_are_refused_without_conformers` |

## `test_search.py`

| Python | Rust |
|---|---|
| `test_each_query_row_finds_itself_first` | `tests/search.rs`: `each_query_row_finds_itself_first` |
| `test_hits_come_best_first_and_ties_keep_database_order` | `tests/search.rs`: `hits_come_best_first_and_ties_keep_database_order` |
| `test_top_keeps_that_many_hits_per_query_row` | `tests/search.rs`: `top_keeps_that_many_hits_per_query_row` |
| `test_a_row_with_an_undefined_moment_comes_last` | `tests/search.rs`: `a_row_with_an_undefined_moment_comes_last` |
| `test_an_empty_database_gives_no_hits` | `tests/search.rs`: `an_empty_database_gives_no_hits` |
| `test_a_top_below_one_is_refused_before_scoring` | Not ported: `top` is `NonZeroUsize`. The CLI keeps the run-time check: `search_refuses_a_top_below_one`. |
| `test_weights_decide_which_usrcat_block_counts` | `tests/search.rs`: `weights_decide_which_usrcat_block_counts` |
| `test_query_and_database_of_different_descriptors_are_refused` | `tests/search.rs`: `query_and_database_of_different_descriptors_are_refused` |
| `test_invalid_weights_are_refused_before_scoring` | `tests/search.rs`: `invalid_weights_are_refused_before_scoring` |

## `test_similarity.py`

| Python | Rust |
|---|---|
| `test_moments_differing_by_one_everywhere_score_one_half` | `tests/similarity.rs`: `moments_differing_by_one_everywhere_score_one_half` |
| `test_the_score_averages_over_the_length_of_the_vectors` | `tests/similarity.rs`: `the_score_averages_over_the_length_of_the_vectors` |
| `test_a_descriptor_is_identical_to_itself` | `tests/similarity.rs`: `a_descriptor_is_identical_to_itself` |
| `test_the_score_is_symmetric` | `tests/similarity.rs`: `the_score_is_symmetric` |
| `test_different_drugs_score_below_one` | `tests/similarity.rs`: `different_drugs_score_below_one` |
| `test_each_row_scores_as_it_would_alone` | `tests/similarity.rs`: `each_row_scores_as_it_would_alone` (a screen against the pairwise function) |
| `test_mismatched_shapes_are_refused` | `tests/similarity.rs`: `mismatched_lengths_are_refused` (2 cases); the matrix-shaped cases do not compile with slices. |
| `test_usrcat_blocks_are_averaged_then_weighted` | `tests/similarity.rs`: `usrcat_blocks_are_averaged_then_weighted` |
| `test_usrcat_and_usr_similarity_agree_on_twelve_moments` | `tests/similarity.rs`: `usrcat_and_usr_similarity_agree_on_twelve_moments` |
| `test_usrcat_similarity_agrees_with_rdkit` | `tests/reference.rs`: `screening_python_moments_gives_python_hits` (4 cases, the three weight settings): against the Python package's scores, which its own test checks against RDKit's `GetUSRScore`. |
| `test_a_usrcat_descriptor_is_identical_to_itself_and_symmetric` | `tests/similarity.rs`: `a_usrcat_descriptor_is_identical_to_itself_and_symmetric` |
| `test_mismatched_usrcat_shapes_are_refused` | `tests/similarity.rs`: `mismatched_usrcat_lengths_are_refused` (2 cases); the matrix-shaped cases do not compile with slices. |
| `test_usrcat_moments_not_in_blocks_of_twelve_are_refused` | `tests/similarity.rs`: `usrcat_moments_not_in_blocks_of_twelve_are_refused` |
| `test_invalid_weights_are_refused` | `tests/similarity.rs`: `invalid_weights_are_refused` |
| `test_default_weights_are_one_per_block` | `tests/similarity.rs`: `default_weights_are_one_per_block` |
| `test_an_empty_database_gives_no_usrcat_scores` | `tests/similarity.rs`: `an_empty_database_gives_no_usrcat_scores` (a screen against an empty table) |
| `test_twelve_moments_take_one_weight` | `tests/similarity.rs`: `twelve_moments_take_one_weight` |
| `test_huge_finite_weights_are_accepted_without_overflow` | `tests/similarity.rs`: `huge_finite_weights_are_accepted_without_overflow` |
