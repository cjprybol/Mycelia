import Test
import Mycelia
import FASTX
import BioSequences
import Kmers
import CodecZlib
import JLD2
import DelimitedFiles
import Logging

if !isdefined(Main, :test_throws_message)
    include(joinpath(dirname(@__DIR__), "test_helpers.jl"))
end

struct ThrowOnWarnLogger <: Logging.AbstractLogger end

Logging.min_enabled_level(::ThrowOnWarnLogger) = Logging.Warn
Logging.shouldlog(::ThrowOnWarnLogger, level, _module, group, id) = level >= Logging.Warn
Logging.catch_exceptions(::ThrowOnWarnLogger) = false

function Logging.handle_message(
        ::ThrowOnWarnLogger,
        level,
        message,
        _module,
        group,
        id,
        file,
        line;
        kwargs...
)
    if level >= Logging.Warn
        throw(ErrorException(string(message)))
    end
    return nothing
end

Test.@testset "K-mer Analysis Additional Coverage" begin
    mktempdir() do temp_dir
        Test.@testset "Jellyfish counts loader" begin
            jellyfish_counts = joinpath(temp_dir, "counts.jf.tsv.gz")
            open(jellyfish_counts, "w") do io
                gzip_stream = CodecZlib.GzipCompressorStream(io)
                write(gzip_stream, "AAA\t3\nTTT\t5\n")
                close(gzip_stream)
            end

            table = Mycelia.load_jellyfish_counts(jellyfish_counts)
            Test.@test size(table, 1) == 2
            Test.@test table[1, 2] == 3
            Test.@test table[2, 2] == 5
            Test.@test table[1, 1] isa Kmers.DNAKmer{3}
            Test.@test table[2, 1] isa Kmers.DNAKmer{3}

            Test.@test_throws AssertionError Mycelia.load_jellyfish_counts(
                joinpath(temp_dir, "counts.tsv.gz"))
        end

        Test.@testset "Reference k-mer counting" begin
            fasta = joinpath(temp_dir, "reference.fasta")
            open(fasta, "w") do io
                FASTX.write(io, FASTX.FASTA.Record("ref", "ATGC"))
            end

            counts = Mycelia.fasta_to_reference_kmer_counts(
                kmer_type = Kmers.DNAKmer{2},
                fasta = fasta
            )

            Test.@test counts[Kmers.DNAKmer{2}("AT")] == 2
            Test.@test counts[Kmers.DNAKmer{2}("TG")] == 1
            Test.@test counts[Kmers.DNAKmer{2}("GC")] == 2
            Test.@test counts[Kmers.DNAKmer{2}("CA")] == 1
        end

        Test.@testset "Sequence count tables" begin
            dna_sequences = [
                BioSequences.LongDNA{4}("ATGC"),
                BioSequences.LongDNA{4}("ATAT")
            ]
            dense = Mycelia.biosequences_to_dense_counts_table(
                biosequences = dna_sequences,
                k = 2
            )
            Test.@test size(dense.kmer_counts_matrix, 2) == 2
            Test.@test size(dense.kmer_counts_matrix, 1) ==
                       length(Mycelia.generate_all_possible_canonical_kmers(2, Mycelia.DNA_ALPHABET))
            Test.@test sum(dense.kmer_counts_matrix[:, 1]) == 3
            Test.@test sum(dense.kmer_counts_matrix[:, 2]) == 3
            test_throws_message(ErrorException, "use sparse counts to count k >= 11") do
                Mycelia.biosequences_to_dense_counts_table(
                    biosequences = dna_sequences,
                    k = 11
                )
            end

            rna_sequences = [
                BioSequences.LongRNA{4}("ACGU"),
                BioSequences.LongRNA{4}("AGGU")
            ]
            sparse_rna = Mycelia.biosequences_to_counts_table(
                biosequences = rna_sequences,
                k = 2
            )
            Test.@test size(sparse_rna.kmer_counts_matrix, 2) == 2
            Test.@test sum(sparse_rna.kmer_counts_matrix[:, 1]) == 3
            Test.@test sum(sparse_rna.kmer_counts_matrix[:, 2]) == 3
            Test.@test all(kmer -> kmer isa Kmers.RNAKmer{2}, sparse_rna.sorted_kmers)

            aa_sequences = [
                BioSequences.LongAA("ACDE"),
                BioSequences.LongAA("ACDF")
            ]
            sparse_aa = Mycelia.biosequences_to_counts_table(
                biosequences = aa_sequences,
                k = 2
            )
            Test.@test size(sparse_aa.kmer_counts_matrix, 2) == 2
            Test.@test sum(sparse_aa.kmer_counts_matrix[:, 1]) == 3
            Test.@test sum(sparse_aa.kmer_counts_matrix[:, 2]) == 3
            Test.@test all(kmer -> kmer isa Kmers.AAKmer{2}, sparse_aa.sorted_kmers)

            test_throws_message(ErrorException, COMMON_ERROR_MESSAGE_FRAGMENTS) do
                Mycelia.biosequences_to_counts_table(
                    biosequences = ["ATGC"],
                    k = 2
                )
            end
        end

        Test.@testset "Result loading edge cases" begin
            missing_path = joinpath(temp_dir, "missing_results.jld2")
            Test.@test isnothing(Mycelia.load_kmer_results(missing_path))

            incomplete_path = joinpath(temp_dir, "incomplete_results.jld2")
            JLD2.jldopen(incomplete_path, "w") do file
                file["kmers"] = [Kmers.DNAKmer{3}("AAA")]
            end
            Test.@test isnothing(Mycelia.load_kmer_results(incomplete_path))

            weird_metadata_path = joinpath(temp_dir, "weird_metadata.jld2")
            JLD2.jldopen(weird_metadata_path, "w") do file
                file["kmers"] = [Kmers.DNAKmer{3}("AAA")]
                file["counts"] = reshape(UInt16[4, 2], 1, 2)
                file["fasta_list"] = ["a.fasta", "b.fasta"]
                file["metadata/k"] = 3
                file["metadata/alphabet"] = 123
            end

            loaded = Mycelia.load_kmer_results(weird_metadata_path)
            Test.@test loaded !== nothing
            Test.@test loaded.metadata["k"] == 3
            Test.@test loaded.metadata["alphabet"] == 123

            symbol_metadata_path = joinpath(temp_dir, "symbol_metadata.jld2")
            JLD2.jldopen(symbol_metadata_path, "w") do file
                file["kmers"] = [Kmers.DNAKmer{3}("AAA")]
                file["counts"] = reshape(UInt16[4, 2], 1, 2)
                file["fasta_list"] = ["a.fasta", "b.fasta"]
                file["metadata/k"] = 3
                file["metadata/alphabet"] = :DNA
            end
            symbol_loaded = Mycelia.load_kmer_results(symbol_metadata_path)
            Test.@test symbol_loaded !== nothing
            Test.@test symbol_loaded.metadata["alphabet"] == :DNA

            malformed_metadata_path = joinpath(temp_dir, "malformed_metadata.jld2")
            JLD2.jldopen(malformed_metadata_path, "w") do file
                file["kmers"] = [Kmers.DNAKmer{3}("AAA")]
                file["counts"] = reshape(UInt16[4, 2], 1, 2)
                file["fasta_list"] = ["a.fasta", "b.fasta"]
                file["metadata/k"] = 3
                file["metadata/alphabet"] = "DNA\0broken"
            end
            malformed_loaded = Mycelia.load_kmer_results(malformed_metadata_path)
            Test.@test malformed_loaded !== nothing
            Test.@test malformed_loaded.metadata["alphabet"] == "DNA\0broken"

            corrupt_path = joinpath(temp_dir, "corrupt_results.jld2")
            write(corrupt_path, "not a jld2 file")
            Test.@test isnothing(Mycelia.load_kmer_results(corrupt_path))
        end

        Test.@testset "Additional helper coverage" begin
            dna_kmer = Kmers.DNAKmer{4}("ATGC")
            rna_kmer = Kmers.RNAKmer{4}("AUGC")
            aa_kmer = Kmers.AAKmer{3}("ACD")

            Test.@test Mycelia._is_nucleotide_sequence(dna_kmer)
            Test.@test Mycelia._is_nucleotide_sequence(rna_kmer)
            Test.@test !Mycelia._is_nucleotide_sequence(aa_kmer)

            Test.@test length(Mycelia._collect_kmers(dna_kmer, 2)) == 3
            Test.@test length(Mycelia._collect_kmers(rna_kmer, 2)) == 3
            Test.@test length(Mycelia._collect_kmers(aa_kmer, 2)) == 2
            test_throws_message(ErrorException, COMMON_ERROR_MESSAGE_FRAGMENTS) do
                Mycelia._collect_kmers("ATGC", 2)
            end

            rna_result = Mycelia.estimate_genome_size_from_kmers(
                BioSequences.LongRNA{4}("ACGUAC"),
                2
            )
            Test.@test rna_result["actual_size"] == 6
            Test.@test rna_result["total_kmers"] == 5
            Test.@test rna_result["estimated_genome_size"] == 4

            aa_result = Mycelia.estimate_genome_size_from_kmers(
                BioSequences.LongAA("ACDE"),
                2
            )
            Test.@test aa_result["actual_size"] == 4
            Test.@test aa_result["total_kmers"] == 3
            Test.@test aa_result["estimated_genome_size"] == 2

            dna_string_result = Mycelia.estimate_genome_size_from_kmers("ATGCAT", 2)
            Test.@test dna_string_result["actual_size"] == 6
            Test.@test dna_string_result["total_kmers"] == 5
            Test.@test dna_string_result["estimated_genome_size"] == 4

            fallback = Mycelia.adaptive_kmer_selection((
                coverage_estimates = Dict(3 => 1.0, 5 => 2.0, 7 => 3.0),
            ); target_coverage = 10.0)
            Test.@test fallback == [7]

            top3 = Mycelia.adaptive_kmer_selection((
                coverage_estimates = Dict(3 => 9.0, 5 => 10.5, 7 => 11.0, 11 => 9.8),
            ); target_coverage = 10.0)
            Test.@test length(top3) == 3
            Test.@test issorted(top3)
            Test.@test all(k -> k in (3, 5, 7, 11), top3)

            test_throws_message(ErrorException, "Invalid alphabet for k-mer generation") do
                Mycelia.generate_all_possible_kmers(2, [1, 2])
            end
        end

        Test.@testset "Dense in-memory counts helper" begin
            fasta_a = joinpath(temp_dir, "dense_a.fasta")
            fasta_b = joinpath(temp_dir, "dense_b.fasta")
            records_a = [FASTX.FASTA.Record("a1", "ATGCAT")]
            records_b = [FASTX.FASTA.Record("b1", "ATATAT")]
            Mycelia.write_fasta(
                outfile = fasta_a,
                records = records_a,
                gzip = false,
                show_progress = false
            )
            Mycelia.write_fasta(
                outfile = fasta_b,
                records = records_b,
                gzip = false,
                show_progress = false
            )

            sorted_kmers = sort(Mycelia.generate_all_possible_canonical_kmers(3, Mycelia.DNA_ALPHABET))
            result_file = joinpath(temp_dir, "dense_counts.jld2")
            dense = Mycelia._dense_kmer_counts_in_memory(
                [fasta_a, fasta_b],
                sorted_kmers,
                Kmers.DNAKmer{3},
                Mycelia.count_canonical_kmers,
                false,
                false,
                UInt8,
                result_file
            )

            Test.@test size(dense.counts) == (length(sorted_kmers), 2)
            Test.@test eltype(dense.counts) == UInt8
            Test.@test sum(dense.counts[:, 1]) == 4
            Test.@test sum(dense.counts[:, 2]) == 4
            Test.@test isfile(result_file)
            Test.@test JLD2.load_object(result_file) == dense
        end

        Test.@testset "Jellyfish histogram conversion" begin
            jellyfish_counts = joinpath(temp_dir, "synthetic_counts.tsv.gz")
            open(jellyfish_counts, "w") do io
                gzip_stream = CodecZlib.GzipCompressorStream(io)
                write(gzip_stream, "AAA\t1\nCCC\t2\nGGG\t2\nTTT\t4\n")
                close(gzip_stream)
            end

            # `jellyfish_counts_to_kmer_frequency_histogram` shells out to the
            # coreutils pipeline gzip|cut|sort|uniq|sed. Skip cleanly when any is
            # absent (e.g. `sort` ENOENT on a minimal CI image) rather than
            # aborting the whole `Pkg.test` suite.
            histogram_tools = ("gzip", "cut", "sort", "uniq", "sed")
            missing_histogram_tools = filter(t -> Sys.which(t) === nothing, collect(histogram_tools))
            if !isempty(missing_histogram_tools)
                Test.@test_skip "Missing external tools for jellyfish histogram: $(join(missing_histogram_tools, ", "))"
            else
                histogram_file = Mycelia.jellyfish_counts_to_kmer_frequency_histogram(jellyfish_counts)
                Test.@test isfile(histogram_file)

                histogram = DelimitedFiles.readdlm(histogram_file, '\t', Int, '\n';
                    skipstart = 1)
                Test.@test size(histogram, 1) == 3
                Test.@test vec(histogram[1, :]) == [1, 1]
                Test.@test vec(histogram[2, :]) == [2, 2]
                Test.@test vec(histogram[3, :]) == [1, 4]

                Test.@test Mycelia.jellyfish_counts_to_kmer_frequency_histogram(jellyfish_counts) ==
                           histogram_file
            end
        end

        Test.@testset "DNA saturation helpers" begin
            fasta = joinpath(temp_dir, "saturation.fasta")
            records = [
                FASTX.FASTA.Record("sat1", "ATGCATGCATGC"),
                FASTX.FASTA.Record("sat2", "ATATATATATAT")
            ]
            Mycelia.write_fasta(
                outfile = fasta,
                records = records,
                gzip = false,
                show_progress = false
            )

            short_probe = Mycelia.assess_dnamer_saturation(
                [fasta],
                Kmers.DNAKmer{3};
                kmers_to_assess = 1,
                power = 10
            )
            Test.@test short_probe.sampling_points == [0, 1]
            Test.@test short_probe.unique_kmer_counts == [0, 0]

            full_probe = Mycelia.assess_dnamer_saturation(
                [fasta],
                Kmers.DNAKmer{3};
                kmers_to_assess = 16,
                power = 2
            )
            Test.@test full_probe.eof == false
            Test.@test length(full_probe.sampling_points) >= 3
            Test.@test full_probe.unique_kmer_counts[1] == 0
            Test.@test issorted(full_probe.sampling_points)

            saturation_outdir = joinpath(temp_dir, "saturation_outputs")
            mkpath(saturation_outdir)
            chosen_k = Mycelia.assess_dnamer_saturation(
                fasta;
                outdir = saturation_outdir,
                power = 2,
                min_k = 3,
                max_k = 5,
                threshold = 2.0,
                kmers_to_assess = 16
            )
            Test.@test chosen_k in (3, 5)
            Test.@test isfile(joinpath(saturation_outdir, "chosen_k.txt"))
            Test.@test isfile(joinpath(saturation_outdir, "$(chosen_k).svg"))
        end

        Test.@testset "K-mer spectra analysis" begin
            forward_reads = joinpath(temp_dir, "spectra_reads.fasta")
            records = [
                FASTX.FASTA.Record("sp1", "ATGCATGCATGCATGC"),
                FASTX.FASTA.Record("sp2", "ATGCATGCATTTATTT"),
                FASTX.FASTA.Record("sp3", "GGGGATGCATGCATGC")
            ]
            Mycelia.write_fasta(
                outfile = forward_reads,
                records = records,
                gzip = false,
                show_progress = false
            )

            output_dir = joinpath(temp_dir, "spectra_output")
            mkpath(output_dir)
            ENV["GKS_WSTYPE"] = "100"
            rate = Mycelia.analyze_kmer_spectra(
                out_directory = output_dir,
                forward_reads = forward_reads,
                k = 3,
                target_coverage = 2
            )

            Test.@test 0 < rate <= 1
            Test.@test isfile(joinpath(output_dir, "peak-detected.png"))
            Test.@test isfile(joinpath(output_dir, "peak-detected.svg"))
            Test.@test isfile(joinpath(output_dir, "downsampling-rate.txt"))
        end

        Test.@testset "Generate and cache k-mer count results" begin
            fasta = joinpath(temp_dir, "generator_input.fasta")
            Mycelia.write_fasta(
                outfile = fasta,
                records = [FASTX.FASTA.Record("gen", "ATGCATGCATGC")],
                gzip = false,
                show_progress = false
            )

            generated = Mycelia.generate_and_save_kmer_counts(
                alphabet = :DNA,
                fastas = [fasta],
                k = 3,
                output_dir = temp_dir,
                filename = "generated_dense.jld2"
            )
            Test.@test isfile(generated)
            loaded = Mycelia.load_kmer_results(generated)
            Test.@test loaded !== nothing
            Test.@test loaded.metadata["k"] == 3
            Test.@test loaded.metadata["alphabet"] == :DNA

            sentinel = Mycelia.load_kmer_results(generated)
            Test.@test sentinel !== nothing
            touched_before = stat(generated).mtime
            repeated = Mycelia.generate_and_save_kmer_counts(
                alphabet = :DNA,
                fastas = [fasta],
                k = 3,
                output_dir = temp_dir,
                filename = "generated_dense.jld2"
            )
            Test.@test repeated == generated
            Test.@test stat(generated).mtime == touched_before

            aa_generated = Mycelia.generate_and_save_kmer_counts(
                alphabet = :AA,
                fastas = [fasta],
                k = 3,
                output_dir = temp_dir,
                filename = "generated_aa.jld2"
            )
            Test.@test isfile(aa_generated)
            test_throws_message(ErrorException, "unrecognized alphabet") do
                Mycelia.generate_and_save_kmer_counts(
                    alphabet = :INVALID,
                    fastas = [fasta],
                    k = 3,
                    output_dir = temp_dir,
                    filename = "bad.jld2"
                )
            end
        end

        Test.@testset "Save/load normalization and spectrum edge cases" begin
            save_base = joinpath(temp_dir, "normalized_kmers")
            kmers = [Kmers.DNAKmer{3}("AAA"), Kmers.DNAKmer{3}("AAC")]
            counts = reshape(UInt8[3, 1, 2, 4], 2, 2)

            Mycelia.save_kmer_results(
                filename = save_base,
                kmers = kmers,
                counts = counts,
                fasta_list = ["a.fasta", "b.fasta"],
                k = 3,
                alphabet = :DNA
            )
            normalized_path = save_base * ".jld2"
            Test.@test isfile(normalized_path)

            loaded = Mycelia.load_kmer_results(normalized_path)
            Test.@test loaded !== nothing
            Test.@test loaded.metadata["alphabet"] == :DNA
            Test.@test loaded.counts == counts

            alternate_path = joinpath(temp_dir, "normalized_kmers.txt")
            cp(normalized_path, alternate_path; force = true)
            same_loaded = Mycelia.load_kmer_results(alternate_path)
            Test.@test same_loaded !== nothing
            Test.@test same_loaded.kmers == kmers

            Test.@test_throws Exception Mycelia.save_kmer_results(
                filename = joinpath(temp_dir, "missing_dir", "write_fail.jld2"),
                kmers = kmers,
                counts = counts,
                fasta_list = ["a.fasta", "b.fasta"],
                k = 3,
                alphabet = :DNA
            )

            no_peak = Mycelia.coverage_peak_from_hist(Dict(1 => 4); min_coverage = 2)
            Test.@test ismissing(no_peak.coverage)
            Test.@test no_peak.kmers == 0

            dict_analysis = Mycelia.analyze_kmer_frequency_spectrum(Dict(
                Kmers.DNAKmer{2}("AT") => 3,
                Kmers.DNAKmer{2}("TG") => 1
            ); min_coverage = 2)
            Test.@test dict_analysis.total_kmers == 4
            Test.@test dict_analysis.unique_kmers == 2
            Test.@test dict_analysis.peak.coverage == 3
            Test.@test dict_analysis.peak.kmers == 1

            vector_analysis = Mycelia.analyze_kmer_frequency_spectrum([1, 1, 2, 4];
                min_coverage = 3)
            Test.@test vector_analysis.histogram[1] == 2
            Test.@test vector_analysis.total_kmers == 8
            Test.@test vector_analysis.unique_kmers == 4
            Test.@test vector_analysis.peak.coverage == 4
            Test.@test vector_analysis.peak.kmers == 1
        end

        Test.@testset "Sketching helper edge cases" begin
            dna_sequence = BioSequences.LongDNA{4}("ATGCAT")

            test_throws_message(ErrorException, COMMON_ERROR_MESSAGE_FRAGMENTS) do
                Mycelia.canonical_minimizers(
                    dna_sequence, 0, 2)
            end
            test_throws_message(ErrorException, COMMON_ERROR_MESSAGE_FRAGMENTS) do
                Mycelia.canonical_minimizers(
                    dna_sequence, 3, 0)
            end
            Test.@test isempty(Mycelia.canonical_minimizers(dna_sequence, 3, 10))
            minimizers = Mycelia.canonical_minimizers(dna_sequence, 3, 2)
            Test.@test minimizers == [
                BioSequences.canonical(Kmers.DNAKmer{3}("ATG")),
                BioSequences.canonical(Kmers.DNAKmer{3}("GCA")),
                BioSequences.canonical(Kmers.DNAKmer{3}("ATG"))
            ]

            canonical_syncmers = Mycelia.open_syncmers(
                dna_sequence, 3, 2, 1; canonical = true)
            Test.@test all(kmer -> kmer isa Kmers.DNAKmer{3}, canonical_syncmers)
            Test.@test length(canonical_syncmers) <=
                       length(Mycelia._collect_kmers(dna_sequence, 3))
            test_throws_message(ErrorException, COMMON_ERROR_MESSAGE_FRAGMENTS) do
                Mycelia.open_syncmers(
                    dna_sequence, 3, 0, 1)
            end
            test_throws_message(ErrorException, COMMON_ERROR_MESSAGE_FRAGMENTS) do
                Mycelia.open_syncmers(
                    dna_sequence, 3, 2, 3)
            end

            canonical_strobes = Mycelia.strobemers(
                dna_sequence, 3, 1, 2; canonical = true)
            Test.@test !isempty(canonical_strobes)
            Test.@test all(strobe ->
                               strobe isa Tuple{Kmers.DNAKmer{3}, Kmers.DNAKmer{3}},
                           canonical_strobes)
            test_throws_message(ErrorException, COMMON_ERROR_MESSAGE_FRAGMENTS) do
                Mycelia.strobemers(dna_sequence, 3, 0, 1)
            end
        end

        Test.@testset "K-mer math and ladder helpers" begin
            Test.@test Mycelia.determine_max_possible_kmers(2, Mycelia.DNA_ALPHABET) == 16
            Test.@test Mycelia.determine_max_canonical_kmers(2, Mycelia.AA_ALPHABET) ==
                       length(Mycelia.AA_ALPHABET)^2
            Test.@test_throws AssertionError Mycelia.determine_max_canonical_kmers(
                2, Mycelia.DNA_ALPHABET)

            possible_aa = Mycelia.generate_all_possible_canonical_kmers(
                2, Mycelia.AA_ALPHABET)
            Test.@test length(possible_aa) == length(Mycelia.AA_ALPHABET)^2

            kmer_index = Dict(
                Kmers.DNAKmer{2}("AT") => 1,
                Kmers.DNAKmer{2}("TG") => 2,
                Kmers.DNAKmer{2}("GC") => 3
            )
            kmer_counts = Dict(
                Kmers.DNAKmer{2}("AT") => 4,
                Kmers.DNAKmer{2}("GC") => 2
            )
            Test.@test Mycelia.kmer_counts_dict_to_vector(kmer_index, kmer_counts) ==
                       [4.0, 0.0, 2.0]

            prime_sequence = Mycelia.ks(min = 3, max = 35)
            Test.@test issorted(prime_sequence)
            Test.@test all(isodd, prime_sequence)
            Test.@test 19 ∉ prime_sequence

            ladder = Mycelia.k_ladder(
                max_k = 31,
                seed_primes = [2, 3, 5, 7],
                read_length = 30,
                read_margin = 20
            )
            Test.@test issorted(ladder)
            Test.@test all(isodd, ladder)
            Test.@test minimum(ladder) >= 3
            Test.@test maximum(ladder) <= 10
        end

        Test.@testset "Window quality and multi-scale analysis" begin
            short_window = BioSequences.LongDNA{4}("AT")
            Test.@test Mycelia.calculate_window_quality(short_window, 3) == 0.0

            balanced_window = BioSequences.LongDNA{4}("ATGCATGC")
            quality = Mycelia.calculate_window_quality(balanced_window, 3)
            Test.@test 0.0 <= quality <= 1.0

            multi_k = Mycelia.multi_scale_kmer_analysis(
                [
                    BioSequences.LongDNA{4}("ATGCATGC"),
                    BioSequences.LongDNA{4}("ATGCATTT")
                ];
                prime_ks = [3, 5],
                window_size = 4,
                step_size = 2
            )
            Test.@test keys(multi_k.multi_k_counts) == keys(multi_k.coverage_estimates)
            Test.@test Set(keys(multi_k.coverage_estimates)) == Set([3, 5])
            Test.@test all(k -> haskey(multi_k.consensus_kmers, k), [3, 5])
            Test.@test all(k -> !isempty(multi_k.quality_profiles[k]), [3, 5])
            Test.@test all(v -> v >= 0.0, values(multi_k.coverage_estimates))

            sparse_multi_k = Mycelia.multi_scale_kmer_analysis(
                [BioSequences.LongDNA{4}("ATGC")];
                prime_ks = [7],
                window_size = 3,
                step_size = 1
            )
            Test.@test sparse_multi_k.coverage_estimates[7] == 0.0
            Test.@test isempty(sparse_multi_k.consensus_kmers[7])
            Test.@test length(sparse_multi_k.quality_profiles[7]) == 2
        end

        Test.@testset "Dense and sparse file count helpers" begin
            fasta = joinpath(temp_dir, "matrix_input.fasta")
            rna_fasta = joinpath(temp_dir, "matrix_input_rna.fasta")
            aa_fasta = joinpath(temp_dir, "matrix_input_aa.fasta")
            Mycelia.write_fasta(
                outfile = fasta,
                records = [FASTX.FASTA.Record("matrix", "ATGCATGC")],
                gzip = false,
                show_progress = false
            )
            Mycelia.write_fasta(
                outfile = rna_fasta,
                records = [FASTX.FASTA.Record("matrix_rna", "AUGCAUGC")],
                gzip = false,
                show_progress = false
            )
            Mycelia.write_fasta(
                outfile = aa_fasta,
                records = [FASTX.FASTA.Record("matrix_aa", "ACDEFG")],
                gzip = false,
                show_progress = false
            )

            dense_cache = joinpath(temp_dir, "dense_cache.jld2")
            dense_result = Mycelia.fasta_list_to_dense_kmer_counts(
                fasta_list = [fasta],
                k = 3,
                alphabet = :DNA,
                result_file = dense_cache,
                force_threading = false,
                force_temp_files = false,
                force_progress_bars = false
            )
            Test.@test isfile(dense_cache)
            Test.@test size(dense_result.counts, 2) == 1

            dense_cached = Mycelia.fasta_list_to_dense_kmer_counts(
                fasta_list = [fasta],
                k = 3,
                alphabet = :DNA,
                result_file = dense_cache
            )
            Test.@test dense_cached == dense_result

            dense_serial_temp = Mycelia.fasta_list_to_dense_kmer_counts(
                fasta_list = [fasta],
                k = 3,
                alphabet = :DNA,
                force_threading = false,
                force_temp_files = true,
                force_progress_bars = false
            )
            Test.@test dense_serial_temp.kmers == dense_result.kmers
            Test.@test dense_serial_temp.counts == dense_result.counts

            dense_rna_result = Mycelia.fasta_list_to_dense_kmer_counts(
                fasta_list = [rna_fasta],
                k = 2,
                alphabet = :RNA,
                force_threading = true,
                force_temp_files = true,
                force_progress_bars = true
            )
            Test.@test size(dense_rna_result.counts, 2) == 1
            Test.@test all(kmer -> kmer isa Kmers.RNAKmer{2}, dense_rna_result.kmers)
            Test.@test dense_rna_result.successful_fasta_list == [rna_fasta]

            dense_aa_result = Mycelia.fasta_list_to_dense_kmer_counts(
                fasta_list = [aa_fasta],
                k = 2,
                alphabet = :AA,
                force_threading = true,
                force_temp_files = true,
                force_progress_bars = true
            )
            Test.@test size(dense_aa_result.counts, 2) == 1
            Test.@test all(kmer -> kmer isa Kmers.AAKmer{2}, dense_aa_result.kmers)
            Test.@test dense_aa_result.successful_fasta_list == [aa_fasta]

            sparse_cache = joinpath(temp_dir, "sparse_cache.jld2")
            sparse_result = Mycelia.fasta_list_to_sparse_kmer_counts(
                fasta_list = [fasta],
                k = 3,
                alphabet = :DNA,
                result_file = sparse_cache,
                skip_rarefaction_plot = true,
                skip_rarefaction_data = true,
                force_threading = false,
                force_temp_files = true,
                force_progress_bars = false
            )
            Test.@test isfile(sparse_cache)
            Test.@test size(sparse_result.counts, 2) == 1

            sparse_cached = Mycelia.fasta_list_to_sparse_kmer_counts(
                fasta_list = [fasta],
                k = 3,
                alphabet = :DNA,
                result_file = sparse_cache,
                skip_rarefaction_plot = true,
                skip_rarefaction_data = true
            )
            Test.@test sparse_cached == sparse_result

            sparse_outdir = joinpath(temp_dir, "sparse_outputs")
            sparse_invalid_cache = joinpath(temp_dir, "sparse_invalid_cache.jld2")
            JLD2.save_object(sparse_invalid_cache, Dict(:counts => 1))
            sparse_recomputed = Mycelia.fasta_list_to_sparse_kmer_counts(
                fasta_list = [fasta],
                k = 3,
                alphabet = :DNA,
                result_file = sparse_invalid_cache,
                out_dir = sparse_outdir,
                rarefaction_data_filename = "curve.tsv",
                skip_rarefaction_plot = true,
                force_threading = false,
                force_temp_files = true,
                force_progress_bars = false
            )
            Test.@test sparse_recomputed.rarefaction_data_path ==
                       joinpath(sparse_outdir, "curve.tsv")

            sparse_force_cache = joinpath(temp_dir, "nested_sparse", "forced_sparse.jld2")
            sparse_forced = Mycelia.fasta_list_to_sparse_kmer_counts(
                fasta_list = [fasta],
                k = 3,
                alphabet = :DNA,
                result_file = sparse_force_cache,
                rarefaction_data_filename = "forced.tsv",
                skip_rarefaction_plot = true,
                force = true,
                force_threading = false,
                force_temp_files = true,
                force_progress_bars = false
            )
            Test.@test sparse_forced.rarefaction_data_path ==
                       joinpath(dirname(sparse_force_cache), "forced.tsv")

            sparse_rna_result = Mycelia.fasta_list_to_sparse_kmer_counts(
                fasta_list = [rna_fasta],
                k = 2,
                alphabet = :RNA,
                skip_rarefaction_plot = true,
                skip_rarefaction_data = true,
                force_threading = false,
                force_temp_files = true,
                force_progress_bars = false
            )
            Test.@test all(kmer -> kmer isa Kmers.RNAKmer{2}, sparse_rna_result.kmers)

            sparse_aa_result = Mycelia.fasta_list_to_sparse_kmer_counts(
                fasta_list = [aa_fasta],
                k = 2,
                alphabet = :AA,
                skip_rarefaction_plot = true,
                skip_rarefaction_data = true,
                force_threading = false,
                force_temp_files = true,
                force_progress_bars = false
            )
            Test.@test all(kmer -> kmer isa Kmers.AAKmer{2}, sparse_aa_result.kmers)

            test_throws_message(ErrorException, COMMON_ERROR_MESSAGE_FRAGMENTS) do
                Mycelia.fasta_list_to_dense_kmer_counts(
                    fasta_list = String[],
                    k = 3,
                    alphabet = :DNA
                )
            end
            test_throws_message(ErrorException, COMMON_ERROR_MESSAGE_FRAGMENTS) do
                Mycelia.fasta_list_to_dense_kmer_counts(
                    fasta_list = [joinpath(temp_dir, "missing.fasta")],
                    k = 3,
                    alphabet = :DNA
                )
            end
            test_throws_message(ErrorException, COMMON_ERROR_MESSAGE_FRAGMENTS) do
                Mycelia.fasta_list_to_dense_kmer_counts(
                    fasta_list = [fasta],
                    k = 3,
                    alphabet = :INVALID
                )
            end
            test_throws_message(ErrorException, COMMON_ERROR_MESSAGE_FRAGMENTS) do
                Mycelia.fasta_list_to_dense_kmer_counts(
                    fasta_list = [aa_fasta],
                    k = 6,
                    alphabet = :AA
                )
            end
            test_throws_message(ErrorException, COMMON_ERROR_MESSAGE_FRAGMENTS) do
                Mycelia.fasta_list_to_dense_kmer_counts(
                    fasta_list = [rna_fasta],
                    k = 12,
                    alphabet = :RNA
                )
            end
            test_throws_message(ErrorException, COMMON_ERROR_MESSAGE_FRAGMENTS) do
                Mycelia.fasta_list_to_sparse_kmer_counts(
                    fasta_list = String[],
                    k = 3,
                    alphabet = :DNA
                )
            end
            test_throws_message(ErrorException, COMMON_ERROR_MESSAGE_FRAGMENTS) do
                Mycelia.fasta_list_to_sparse_kmer_counts(
                    fasta_list = [fasta],
                    k = 3,
                    alphabet = :INVALID,
                    skip_rarefaction_plot = true,
                    skip_rarefaction_data = true
                )
            end
        end

        Test.@testset "Count dispatch and empty sparse results" begin
            dna_fasta = joinpath(temp_dir, "dispatch_dna.fasta")
            dna_fasta_2 = joinpath(temp_dir, "dispatch_dna_2.fasta")
            rna_fasta = joinpath(temp_dir, "dispatch_rna.fasta")
            aa_fasta = joinpath(temp_dir, "dispatch_aa.fasta")

            Mycelia.write_fasta(
                outfile = dna_fasta,
                records = [FASTX.FASTA.Record("dna1", "ATGCAT")],
                gzip = false,
                show_progress = false
            )
            Mycelia.write_fasta(
                outfile = dna_fasta_2,
                records = [FASTX.FASTA.Record("dna2", "GGGAAA")],
                gzip = false,
                show_progress = false
            )
            Mycelia.write_fasta(
                outfile = rna_fasta,
                records = [FASTX.FASTA.Record("rna1", "AUGCAU")],
                gzip = false,
                show_progress = false
            )
            Mycelia.write_fasta(
                outfile = aa_fasta,
                records = [FASTX.FASTA.Record("aa1", "ACDEFG")],
                gzip = false,
                show_progress = false
            )

            dna_record_counts = Mycelia.count_kmers(
                Kmers.DNAKmer{3},
                FASTX.FASTA.Record("dna_record", "ATGCAT")
            )
            Test.@test sum(values(dna_record_counts)) == 4

            rna_record_counts = Mycelia.count_kmers(
                Kmers.RNAKmer{3},
                FASTX.FASTA.Record("rna_record", "AUGCAU")
            )
            Test.@test sum(values(rna_record_counts)) == 4

            aa_record_counts = Mycelia.count_kmers(
                Kmers.AAKmer{2},
                FASTX.FASTA.Record("aa_record", "ACDEFG")
            )
            Test.@test sum(values(aa_record_counts)) == 5

            open(dna_fasta) do io
                reader_counts = Mycelia.count_kmers(Kmers.DNAKmer{3}, FASTX.FASTA.Reader(io))
                Test.@test sum(values(reader_counts)) == 4
            end

            merged_counts = Mycelia.count_kmers(Kmers.DNAKmer{3}, [dna_fasta, dna_fasta_2])
            Test.@test sum(values(merged_counts)) == 8

            canonical_counts = Mycelia.count_canonical_kmers(
                Kmers.DNAKmer{3},
                [dna_fasta, dna_fasta_2]
            )
            Test.@test sum(values(canonical_counts)) == 8

            short_fasta = joinpath(temp_dir, "too_short.fasta")
            Mycelia.write_fasta(
                outfile = short_fasta,
                records = [FASTX.FASTA.Record("short", "AT")],
                gzip = false,
                show_progress = false
            )

            empty_sparse_cache = joinpath(temp_dir, "empty_sparse_cache.jld2")
            empty_sparse = Mycelia.fasta_list_to_sparse_kmer_counts(
                fasta_list = [short_fasta],
                k = 3,
                alphabet = :DNA,
                result_file = empty_sparse_cache,
                skip_rarefaction_plot = true,
                skip_rarefaction_data = true,
                force_threading = false,
                force_temp_files = true,
                force_progress_bars = false
            )
            Test.@test isempty(empty_sparse.kmers)
            Test.@test size(empty_sparse.counts) == (0, 1)
            Test.@test isfile(empty_sparse_cache)
            test_throws_message(ErrorException, COMMON_ERROR_MESSAGE_FRAGMENTS) do
                Mycelia.biosequences_to_dense_counts_table(
                    biosequences = ["ATGC"],
                    k = 2
                )
            end
        end

        Test.@testset "Sparse generation and fallback branches" begin
            dna_sparse_fasta = joinpath(temp_dir, "sparse_generation_dna.fasta")
            rna_sparse_fasta = joinpath(temp_dir, "sparse_generation_rna.fasta")
            aa_sparse_fasta = joinpath(temp_dir, "sparse_generation_aa.fasta")

            Mycelia.write_fasta(
                outfile = dna_sparse_fasta,
                records = [FASTX.FASTA.Record("dna_sparse", "ATGCATGCATGC")],
                gzip = false,
                show_progress = false
            )
            Mycelia.write_fasta(
                outfile = rna_sparse_fasta,
                records = [FASTX.FASTA.Record("rna_sparse", "AUGCAUGCAUGC")],
                gzip = false,
                show_progress = false
            )
            Mycelia.write_fasta(
                outfile = aa_sparse_fasta,
                records = [FASTX.FASTA.Record("aa_sparse", "ACDEFGHIK")],
                gzip = false,
                show_progress = false
            )

            auto_generated = Mycelia.generate_and_save_kmer_counts(
                alphabet = :DNA,
                fastas = [dna_sparse_fasta],
                k = 10,
                output_dir = temp_dir
            )
            Test.@test isfile(auto_generated)
            Test.@test occursin(".dna10mers.jld2", Base.Filesystem.basename(auto_generated))
            auto_loaded = Mycelia.load_kmer_results(auto_generated)
            Test.@test auto_loaded !== nothing
            Test.@test auto_loaded.metadata["alphabet"] == :DNA
            Test.@test auto_loaded.metadata["k"] == 10

            rna_sparse_generated = Mycelia.generate_and_save_kmer_counts(
                alphabet = :RNA,
                fastas = [rna_sparse_fasta],
                k = 10,
                output_dir = temp_dir,
                filename = "generated_rna_sparse.jld2"
            )
            Test.@test isfile(rna_sparse_generated)
            rna_loaded = Mycelia.load_kmer_results(rna_sparse_generated)
            Test.@test rna_loaded !== nothing
            Test.@test rna_loaded.metadata["alphabet"] == :RNA

            aa_sparse_generated = Mycelia.generate_and_save_kmer_counts(
                alphabet = :AA,
                fastas = [aa_sparse_fasta],
                k = 4,
                output_dir = temp_dir,
                filename = "generated_aa_sparse.jld2"
            )
            Test.@test isfile(aa_sparse_generated)
            aa_loaded = Mycelia.load_kmer_results(aa_sparse_generated)
            Test.@test aa_loaded !== nothing
            Test.@test aa_loaded.metadata["alphabet"] == :AA

            rarefaction_cache = joinpath(temp_dir, "force_sparse_cache.jld2")
            Mycelia.fasta_list_to_sparse_kmer_counts(
                fasta_list = [dna_sparse_fasta],
                k = 3,
                alphabet = :DNA,
                result_file = rarefaction_cache,
                skip_rarefaction_plot = true,
                skip_rarefaction_data = true,
                force_threading = false,
                force_temp_files = true,
                force_progress_bars = false
            )
            Test.@test isfile(rarefaction_cache)

            rarefaction_outdir = joinpath(temp_dir, "forced_rarefaction")
            forced_sparse = Mycelia.fasta_list_to_sparse_kmer_counts(
                fasta_list = [dna_sparse_fasta],
                k = 3,
                alphabet = :DNA,
                result_file = rarefaction_cache,
                out_dir = rarefaction_outdir,
                rarefaction_data_filename = "forced_rarefaction.tsv",
                rarefaction_plot_basename = "forced_rarefaction",
                show_rarefaction_plot = false,
                skip_rarefaction_plot = false,
                skip_rarefaction_data = false,
                force = true,
                force_threading = false,
                force_temp_files = true,
                force_progress_bars = true
            )
            Test.@test forced_sparse.rarefaction_data_path ==
                       joinpath(rarefaction_outdir, "forced_rarefaction.tsv")
            Test.@test isfile(forced_sparse.rarefaction_data_path)

            threaded_dense_bad_dir = joinpath(temp_dir, "missing_dense_dir", "threaded.jld2")
            threaded_sorted_kmers = sort(Mycelia.generate_all_possible_canonical_kmers(
                3, Mycelia.DNA_ALPHABET))
            threaded_dense = Mycelia._dense_kmer_counts_in_memory(
                [dna_sparse_fasta, rna_sparse_fasta],
                threaded_sorted_kmers,
                Kmers.DNAKmer{3},
                Mycelia.count_canonical_kmers,
                true,
                true,
                UInt16,
                threaded_dense_bad_dir
            )
            Test.@test size(threaded_dense.counts) == (length(threaded_sorted_kmers), 2)
            Test.@test sum(threaded_dense.counts[:, 1]) == 10
            Test.@test sum(threaded_dense.counts[:, 2]) == 0
            Test.@test !isfile(threaded_dense_bad_dir)

            dense_temp_fail = Mycelia.fasta_list_to_dense_kmer_counts(
                fasta_list = [rna_sparse_fasta],
                k = 3,
                alphabet = :DNA,
                force_threading = false,
                force_temp_files = true,
                force_progress_bars = true
            )
            Test.@test isempty(dense_temp_fail.successful_fasta_list)
            Test.@test length(dense_temp_fail.error_log) == 1
            Test.@test size(dense_temp_fail.counts, 2) == 0

            aa_record_estimate = Mycelia.estimate_genome_size_from_kmers(
                [FASTX.FASTA.Record("aa_record", "ACDEFG")],
                2
            )
            Test.@test aa_record_estimate["num_records"] == 1
            Test.@test aa_record_estimate["actual_size"] == 6

            test_throws_message(ErrorException, "Invalid alphabet for k-mer generation") do
                Mycelia.generate_all_possible_canonical_kmers(2, [1, 2])
            end
        end

        Test.@testset "Sparse generation writes rarefaction outputs to output_dir" begin
            # Regression guard: generate_and_save_kmer_counts must hand its
            # output_dir to the sparse counter. When it does not, the rarefaction
            # table (.tsv) and its plot (.png, .pdf, .svg) land in the working
            # directory instead. DNA/RNA (k > 9) and AA (k > 3) cover both sparse
            # call sites. The expected file-name suffixes are pinned here, not
            # read back from Mycelia; the timestamp prefix is not checked.
            passthrough_cases = (
                (label = "dna", alphabet = :DNA, k = 10, sequence = "ATGCATGCATGC",
                    stem = ".dna10mer_rarefaction"),
                (label = "rna", alphabet = :RNA, k = 10, sequence = "AUGCAUGCAUGC",
                    stem = ".rna10mer_rarefaction"),
                (label = "aa", alphabet = :AA, k = 4, sequence = "ACDEFGHIK",
                    stem = ".aa4mer_rarefaction")
            )
            Test.@testset "$(case.label)" for case in passthrough_cases
                passthrough_fasta = joinpath(temp_dir, "passthrough_$(case.label).fasta")
                Mycelia.write_fasta(
                    outfile = passthrough_fasta,
                    records = [FASTX.FASTA.Record(
                        "passthrough_$(case.label)", case.sequence)],
                    gzip = false,
                    show_progress = false
                )
                requested_output_dir = joinpath(
                    temp_dir, "passthrough_output_$(case.label)")
                mkpath(requested_output_dir)

                mktempdir() do working_dir
                    passthrough_result = cd(working_dir) do
                        Mycelia.generate_and_save_kmer_counts(
                            alphabet = case.alphabet,
                            fastas = [passthrough_fasta],
                            k = case.k,
                            output_dir = requested_output_dir
                        )
                    end
                    # These two pin the returned path, which never depended on the fix;
                    # the leak and per-extension checks below are what test it.
                    Test.@test isfile(passthrough_result)
                    Test.@test dirname(passthrough_result) == requested_output_dir

                    leaked_into_working_dir = filter(
                        name -> occursin("rarefaction", name), readdir(working_dir))
                    Test.@test leaked_into_working_dir == String[]
                end

                written_to_output_dir = readdir(requested_output_dir)
                for extension in (".tsv", ".png", ".pdf", ".svg")
                    Test.@test count(
                        name -> endswith(name, case.stem * extension),
                        written_to_output_dir
                    ) == 1
                end
            end
        end

        Test.@testset "Count element type and serial fallback branches" begin
            dense_ok_fasta = joinpath(temp_dir, "dense_ok.fasta")
            dense_bad_fasta = joinpath(temp_dir, "dense_bad.fasta")
            dense_invalid_fasta = joinpath(temp_dir, "dense_invalid.fasta")
            sparse_uint16_fasta = joinpath(temp_dir, "sparse_uint16.fasta")
            sparse_uint32_fasta = joinpath(temp_dir, "sparse_uint32.fasta")

            Mycelia.write_fasta(
                outfile = dense_ok_fasta,
                records = [FASTX.FASTA.Record("dense_ok", repeat("A", 10))],
                gzip = false,
                show_progress = false
            )
            Mycelia.write_fasta(
                outfile = dense_bad_fasta,
                records = [FASTX.FASTA.Record("dense_bad", repeat("U", 8))],
                gzip = false,
                show_progress = false
            )
            write(dense_invalid_fasta, "not fasta\nATGC\n")
            Mycelia.write_fasta(
                outfile = sparse_uint16_fasta,
                records = [FASTX.FASTA.Record("sparse_uint16", repeat("A", 300))],
                gzip = false,
                show_progress = false
            )
            Mycelia.write_fasta(
                outfile = sparse_uint32_fasta,
                records = [FASTX.FASTA.Record("sparse_uint32", repeat("A", 70000))],
                gzip = false,
                show_progress = false
            )

            serial_sorted_kmers = sort(Mycelia.generate_all_possible_canonical_kmers(
                1, Mycelia.DNA_ALPHABET))
            serial_dense = Mycelia._dense_kmer_counts_in_memory(
                [dense_ok_fasta, dense_bad_fasta],
                serial_sorted_kmers,
                Kmers.DNAKmer{1},
                Mycelia.count_canonical_kmers,
                false,
                true,
                nothing,
                nothing
            )
            Test.@test size(serial_dense.counts) == (length(serial_sorted_kmers), 2)
            Test.@test sum(serial_dense.counts[:, 1]) == 10
            Test.@test sum(serial_dense.counts[:, 2]) == 0

            Test.@test_throws InexactError Mycelia._dense_kmer_counts_in_memory(
                [sparse_uint16_fasta],
                serial_sorted_kmers,
                Kmers.DNAKmer{1},
                Mycelia.count_canonical_kmers,
                false,
                false,
                UInt8,
                nothing
            )

            sparse_uint16 = Mycelia.fasta_list_to_sparse_kmer_counts(
                fasta_list = [sparse_uint16_fasta],
                k = 1,
                alphabet = :DNA,
                skip_rarefaction_plot = true,
                skip_rarefaction_data = true,
                force_threading = false,
                force_temp_files = true,
                force_progress_bars = false
            )
            Test.@test eltype(sparse_uint16.counts) == UInt16
            Test.@test sum(sparse_uint16.counts) == 300

            sparse_uint32 = Mycelia.fasta_list_to_sparse_kmer_counts(
                fasta_list = [sparse_uint32_fasta],
                k = 1,
                alphabet = :DNA,
                skip_rarefaction_plot = true,
                skip_rarefaction_data = true,
                force_threading = false,
                force_temp_files = true,
                force_progress_bars = false
            )
            Test.@test eltype(sparse_uint32.counts) == UInt32
            Test.@test sum(sparse_uint32.counts) == 70000

            sparse_missing_result = joinpath(temp_dir, "missing_sparse_dir", "sparse_result.jld2")
            sparse_custom_type = Mycelia.fasta_list_to_sparse_kmer_counts(
                fasta_list = [sparse_uint16_fasta],
                k = 1,
                alphabet = :DNA,
                result_file = sparse_missing_result,
                count_element_type = UInt16,
                skip_rarefaction_plot = true,
                skip_rarefaction_data = true,
                force_threading = false,
                force_temp_files = true,
                force_progress_bars = false
            )
            Test.@test eltype(sparse_custom_type.counts) == UInt16
            Test.@test isfile(sparse_missing_result)

            sparse_missing_rarefaction = Mycelia.fasta_list_to_sparse_kmer_counts(
                fasta_list = [sparse_uint16_fasta, dense_bad_fasta],
                k = 1,
                alphabet = :DNA,
                out_dir = joinpath(temp_dir, "sparse_missing_rarefaction"),
                rarefaction_plot_basename = "missing_rarefaction",
                skip_rarefaction_plot = false,
                skip_rarefaction_data = true,
                force_threading = false,
                force_temp_files = true,
                force_progress_bars = true
            )
            Test.@test eltype(sparse_missing_rarefaction.counts) == UInt16
            Test.@test size(sparse_missing_rarefaction.counts, 2) == 2
            Test.@test sum(sparse_missing_rarefaction.counts[:, 1]) == 300
            Test.@test sum(sparse_missing_rarefaction.counts[:, 2]) == 0
            Test.@test !isfile(sparse_missing_rarefaction.rarefaction_data_path)

            dense_temp_saved_result = joinpath(temp_dir, "dense_temp_saved_result.jld2")
            dense_temp_saved = Mycelia.fasta_list_to_dense_kmer_counts(
                fasta_list = [dense_ok_fasta, dense_invalid_fasta],
                k = 1,
                alphabet = :DNA,
                count_element_type = UInt16,
                result_file = dense_temp_saved_result,
                force_threading = false,
                force_temp_files = true,
                force_progress_bars = true
            )
            Test.@test dense_temp_saved.successful_fasta_list == [dense_ok_fasta]
            Test.@test length(dense_temp_saved.error_log) == 1
            Test.@test eltype(dense_temp_saved.counts) == UInt16
            Test.@test size(dense_temp_saved.counts, 2) == 1
            Test.@test sum(dense_temp_saved.counts[:, 1]) == 10
            Test.@test isfile(dense_temp_saved_result)
            Test.@test JLD2.load_object(dense_temp_saved_result) == dense_temp_saved

            dense_missing_result = joinpath(temp_dir, "missing_dense_temp", "dense_result.jld2")
            dense_missing = Mycelia.fasta_list_to_dense_kmer_counts(
                fasta_list = [sparse_uint16_fasta],
                k = 1,
                alphabet = :DNA,
                count_element_type = UInt8,
                result_file = dense_missing_result,
                force_threading = false,
                force_temp_files = true,
                force_progress_bars = true
            )
            Test.@test dense_missing.successful_fasta_list == [sparse_uint16_fasta]
            Test.@test length(dense_missing.error_log) == 1
            Test.@test occursin("InexactError", dense_missing.error_log[1][2])
            Test.@test eltype(dense_missing.counts) == UInt8
            Test.@test size(dense_missing.counts, 2) == 1
            Test.@test sum(dense_missing.counts[:, 1]) == 0
            Test.@test !isfile(dense_missing_result)

            dense_uint32 = Mycelia.fasta_list_to_dense_kmer_counts(
                fasta_list = [sparse_uint32_fasta],
                k = 1,
                alphabet = :DNA,
                force_threading = false,
                force_temp_files = true,
                force_progress_bars = false
            )
            Test.@test eltype(dense_uint32.counts) == UInt32
            Test.@test sum(dense_uint32.counts[:, 1]) == 70000

            # This assertion relies on ThrowOnWarnLogger/Logging.handle_message
            # rethrowing the dense-count validation warning synchronously before
            # the force branch can materialize the expensive k=12 dense universe.
            force_warning = try
                Logging.with_logger(ThrowOnWarnLogger()) do
                    Mycelia.fasta_list_to_dense_kmer_counts(
                        fasta_list = [sparse_uint16_fasta],
                        k = 12,
                        alphabet = :DNA,
                        force = true,
                        force_threading = false,
                        force_temp_files = true,
                        force_progress_bars = false
                    )
                end
                nothing
            catch e
                e
            end
            Test.@test force_warning isa ErrorException
            Test.@test occursin(
                "k should be a positive integer <= 11 for alphabet :DNA or :RNA",
                sprint(showerror, force_warning)
            )
        end
    end
end
