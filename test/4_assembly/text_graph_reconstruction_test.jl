# Text graph reconstruction, GFA depth, and Unicode indexing.
#
# Covers behaviors that the n-gram and k-mer tests did not exercise:
#   - sequences rebuilt from token graphs, whose vertices do not overlap
#   - the overlap recorded on an edge as the single source of truth
#   - GFA depth for the reduced memory profiles
#   - character (not byte) indexing in incremental n-gram addition and in the
#     string overlap search

import Test
import Mycelia
import MetaGraphsNext
import Graphs

# Message of the exception thrown by `f`, or `nothing` when it does not throw.
function _text_graph_error_message(f::Function)::Union{Nothing, String}
    try
        f()
    catch err
        return sprint(showerror, err)
    end
    return nothing
end

function _text_graph_ngrams(text::String, n::Int)::Vector{String}
    chars = collect(text)
    return [String(chars[i:(i + n - 1)]) for i in 1:(length(chars) - n + 1)]
end

# A `generate_sequences`-shaped result that replays `tokens` as a walk.
function _text_graph_replayed_result(tokens::Vector{String})
    steps = [Mycelia.Rhizomorph.WalkStep(
                 token, Mycelia.Rhizomorph.Forward, 1.0, 1.0) for token in tokens]
    sequence = join(tokens)
    return (
        sequence = sequence,
        path = Mycelia.Rhizomorph.GraphPath(steps),
        walk_probability = 1.0,
        length = length(sequence)
    )
end

function _text_graph_gfa_depths(path::String)::Vector{Int}
    return [parse(Int, last(split(line, "DP:f:")))
            for line in readlines(path) if startswith(line, "S\t")]
end

Test.@testset "Text graph reconstruction" begin
    the = "\u2581The"
    cat = "\u2581cat"
    dog = "\u2581dog"
    sat = "\u2581sat"

    Test.@testset "token graph walks concatenate whole tokens" begin
        graph = Mycelia.Rhizomorph.build_token_graph([[the, cat, sat]])
        weighted = Mycelia.Rhizomorph.weighted_graph_from_rhizomorph(graph)
        results = Mycelia.Rhizomorph.generate_sequences(
            weighted, 1; walk_length = 2, seed = 1, start_vertices = [the])
        result = only(results)
        Test.@test string(result.sequence) == the * cat * sat
        Test.@test result.length == length(the * cat * sat)
        Test.@test weighted[the, cat].label_overlap == 0
    end

    Test.@testset "raw token paths concatenate whole tokens" begin
        graph = Mycelia.Rhizomorph.build_token_graph([[the, cat, sat]])
        Test.@test Mycelia.Rhizomorph.path_to_sequence([the, cat, sat], graph) ==
                   the * cat * sat
    end

    Test.@testset "equal-length tokens that do not overlap are concatenated" begin
        # Every token has three characters, and "abc" -> "bcd" overlaps by two,
        # but "bcd" -> "xyz" does not, so this is not an n-gram graph.
        graph = Mycelia.Rhizomorph.build_token_graph([["abc", "bcd", "xyz"]])
        weighted = Mycelia.Rhizomorph.weighted_graph_from_rhizomorph(graph)
        result = only(Mycelia.Rhizomorph.generate_sequences(
            weighted, 1; walk_length = 2, seed = 1, start_vertices = ["abc"]))
        Test.@test string(result.sequence) == "abcbcdxyz"
    end

    Test.@testset "n-gram graph walks still overlap by n - 1" begin
        text = "ABCDEF"
        graph = Mycelia.Rhizomorph.build_ngram_graph([text], 3)
        weighted = Mycelia.Rhizomorph.weighted_graph_from_rhizomorph(graph)
        result = only(Mycelia.Rhizomorph.generate_sequences(
            weighted, 1; walk_length = 10, seed = 1, start_vertices = ["ABC"]))
        Test.@test string(result.sequence) == text
        Test.@test weighted["ABC", "BCD"].label_overlap == 2
        Test.@test Mycelia.Rhizomorph.path_to_sequence(
            ["ABC", "BCD", "CDE", "DEF"], graph) == text
    end

    Test.@testset "multibyte n-gram walks rebuild the input" begin
        text = "\u043f\u0440\u0438\u0432\u0435\u0442 \u043c\u0438\u0440"
        grams = _text_graph_ngrams(text, 3)
        graph = Mycelia.Rhizomorph.build_ngram_graph([text], 3)
        weighted = Mycelia.Rhizomorph.weighted_graph_from_rhizomorph(graph)
        result = only(Mycelia.Rhizomorph.generate_sequences(
            weighted, 1; walk_length = 20, seed = 1, start_vertices = [first(grams)]))
        Test.@test string(result.sequence) == text
    end

    Test.@testset "build_token_graph records a caller-supplied overlap" begin
        text = "the cat sat"
        grams = _text_graph_ngrams(text, 3)
        graph = Mycelia.Rhizomorph.build_token_graph([grams]; overlap = 2)
        Test.@test all(graph[src, dst].overlap_length == 2
        for (src, dst) in MetaGraphsNext.edge_labels(graph))

        weighted = Mycelia.Rhizomorph.weighted_graph_from_rhizomorph(graph)
        result = only(Mycelia.Rhizomorph.generate_sequences(
            weighted, 1; walk_length = 20, seed = 1, start_vertices = [first(grams)]))
        Test.@test string(result.sequence) == text

        gfa = joinpath(mktempdir(), "ngram_tokens.gfa")
        Mycelia.Rhizomorph.write_gfa_next(graph, gfa)
        links = [line for line in readlines(gfa) if startswith(line, "L\t")]
        Test.@test !isempty(links)
        Test.@test all(endswith(link, "\t2M") for link in links)
    end

    Test.@testset "build_token_graph rejects an overlap its tokens do not have" begin
        message = _text_graph_error_message() do
            Mycelia.Rhizomorph.build_token_graph([[the, cat, sat]]; overlap = 2)
        end
        Test.@test message !== nothing
        Test.@test occursin("overlap", message)
        Test.@test occursin(cat, message)

        negative = _text_graph_error_message() do
            Mycelia.Rhizomorph.build_token_graph([[the, cat]]; overlap = -1)
        end
        Test.@test negative !== nothing
        Test.@test occursin("non-negative", negative)
    end

    Test.@testset "n-gram graphs built as token graphs keep their reconstruction" begin
        # Graphs built before `overlap` existed record 0 on every edge although
        # each vertex repeats the last n - 1 characters of its predecessor.
        text = "the cat sat"
        grams = _text_graph_ngrams(text, 3)
        graph = Mycelia.Rhizomorph.build_token_graph([grams])
        Test.@test Mycelia.Rhizomorph.inferred_ngram_overlap(graph) == 2

        weighted = Test.@test_logs (:warn, r"n-gram") match_mode=:any begin
            Mycelia.Rhizomorph.weighted_graph_from_rhizomorph(graph)
        end
        Test.@test weighted[grams[1], grams[2]].label_overlap == 2
        result = only(Mycelia.Rhizomorph.generate_sequences(
            weighted, 1; walk_length = 20, seed = 1, start_vertices = [first(grams)]))
        Test.@test string(result.sequence) == text
        Test.@test Mycelia.Rhizomorph.path_to_sequence(grams, graph) == text

        # Not inferred for real token graphs.
        tokens = Mycelia.Rhizomorph.build_token_graph([[the, cat, sat]])
        Test.@test Mycelia.Rhizomorph.inferred_ngram_overlap(tokens) === nothing
    end
end

Test.@testset "Generation quality on token graphs" begin
    the = "\u2581The"
    cat = "\u2581cat"
    dog = "\u2581dog"
    sat = "\u2581sat"
    down = "\u2581down"
    sentences = [[the, cat, sat, down], [the, dog, sat, down]]
    graph = Mycelia.Rhizomorph.build_token_graph(sentences)

    Test.@testset "replaying the training sentences has zero divergence" begin
        results = [_text_graph_replayed_result(sentence) for sentence in sentences]
        quality = Mycelia.Rhizomorph.evaluate_generation_quality(
            results, graph; metrics = [:kmer_divergence, :diversity, :zipf])
        Test.@test isapprox(quality[:kmer_divergence], 0.0; atol = 1e-12)
        Test.@test quality[:diversity] == 1.0
        Test.@test isfinite(quality[:zipf])
    end

    Test.@testset "a partial replay is penalized" begin
        results = [_text_graph_replayed_result([the, cat])]
        quality = Mycelia.Rhizomorph.evaluate_generation_quality(
            results, graph; metrics = [:kmer_divergence, :diversity])
        Test.@test quality[:kmer_divergence] > 0.0
        Test.@test isapprox(quality[:diversity], 2 / 5)
    end

    Test.@testset "the string method refuses labels of unequal length" begin
        message = _text_graph_error_message() do
            Mycelia.Rhizomorph.evaluate_generation_quality(
                [the * cat * sat * down], graph; metrics = [:kmer_divergence])
        end
        Test.@test message !== nothing
        Test.@test occursin("different lengths", message)
        Test.@test occursin("generate_sequences", message)

        # Metrics that do not depend on a window length are still available.
        quality = Mycelia.Rhizomorph.evaluate_generation_quality(
            [the * cat * sat * down], graph; metrics = [:zipf])
        Test.@test isfinite(quality[:zipf])

        # The graph is refused whether or not anything was generated.
        empty_message = _text_graph_error_message() do
            Mycelia.Rhizomorph.evaluate_generation_quality(
                String[], graph; metrics = [:diversity])
        end
        Test.@test empty_message !== nothing
        Test.@test occursin("different lengths", empty_message)
    end

    Test.@testset "equal-length tokens that do not overlap are refused as strings" begin
        # Non-overlapping codon tokens share a length, but a window of three
        # characters slid over their concatenation is mostly not a token.
        codons = [["ATG", "GCC", "TAA"], ["ATG", "GCC", "GCC", "TAA"]]
        codon_graph = Mycelia.Rhizomorph.build_token_graph(codons)
        message = _text_graph_error_message() do
            Mycelia.Rhizomorph.evaluate_generation_quality(
                ["ATGGCCTAA"], codon_graph; metrics = [:diversity])
        end
        Test.@test message !== nothing
        Test.@test occursin("overlap of 0 rather than 2", message)
        Test.@test occursin("generate_sequences", message)

        results = [_text_graph_replayed_result(tokens) for tokens in codons]
        quality = Mycelia.Rhizomorph.evaluate_generation_quality(
            results, codon_graph; metrics = [:kmer_divergence, :diversity])
        Test.@test isapprox(quality[:kmer_divergence], 0.0; atol = 1e-12)
        Test.@test quality[:diversity] == 1.0
    end

    Test.@testset "a weighted graph has no training profile" begin
        weighted = Mycelia.Rhizomorph.weighted_graph_from_rhizomorph(graph)
        results = [_text_graph_replayed_result(sentence) for sentence in sentences]
        message = _text_graph_error_message() do
            Mycelia.Rhizomorph.evaluate_generation_quality(
                results, weighted; metrics = [:kmer_divergence])
        end
        Test.@test message !== nothing
        Test.@test occursin("no evidence", message)
        Test.@test occursin("weighted_graph_from_rhizomorph", message)

        # Diversity needs only the vertices.
        quality = Mycelia.Rhizomorph.evaluate_generation_quality(
            results, weighted; metrics = [:diversity])
        Test.@test quality[:diversity] == 1.0
    end

    Test.@testset "named tuples must be generation results" begin
        message = _text_graph_error_message() do
            Mycelia.Rhizomorph.evaluate_generation_quality(
                [(sequence = "abc",)], graph; metrics = [:zipf])
        end
        Test.@test message !== nothing
        Test.@test occursin("generate_sequences", message)
        Test.@test occursin("path", message)
    end

    Test.@testset "both methods agree on fixed-length graphs" begin
        ngram_graph = Mycelia.Rhizomorph.build_ngram_graph(
            ["the cat sat on the mat", "the dog sat on the log"], 3)
        weighted = Mycelia.Rhizomorph.weighted_graph_from_rhizomorph(ngram_graph)
        results = Mycelia.Rhizomorph.generate_sequences(
            weighted, 6; walk_length = 12, seed = 7)
        Test.@test !isempty(results)
        from_results = Mycelia.Rhizomorph.evaluate_generation_quality(
            results, ngram_graph; metrics = [:kmer_divergence, :diversity])
        from_strings = Mycelia.Rhizomorph.evaluate_generation_quality(
            [string(result.sequence) for result in results], ngram_graph;
            metrics = [:kmer_divergence, :diversity])
        Test.@test isapprox(from_results[:kmer_divergence], from_strings[:kmer_divergence])
        Test.@test isapprox(from_results[:diversity], from_strings[:diversity])

        records = [Mycelia.FASTX.FASTA.Record("r1", "ACGTTGCAACGGTACCA"),
            Mycelia.FASTX.FASTA.Record("r2", "TTGCAACGGTACCAGAT")]
        kmer_graph = Mycelia.Rhizomorph.build_kmer_graph(records, 5)
        kmer_results = Mycelia.Rhizomorph.generate_sequences(
            Mycelia.Rhizomorph.weighted_graph_from_rhizomorph(kmer_graph), 6;
            walk_length = 8, seed = 7)
        Test.@test !isempty(kmer_results)
        kmer_metrics = [:gc_content, :kmer_divergence, :diversity]
        kmer_from_results = Mycelia.Rhizomorph.evaluate_generation_quality(
            kmer_results, kmer_graph; metrics = kmer_metrics)
        kmer_from_strings = Mycelia.Rhizomorph.evaluate_generation_quality(
            [string(result.sequence) for result in kmer_results], kmer_graph;
            metrics = kmer_metrics)
        for metric in kmer_metrics
            Test.@test isapprox(kmer_from_results[metric], kmer_from_strings[metric])
        end
        Test.@test 0.0 < kmer_from_results[:diversity] <= 1.0
    end

    Test.@testset "empty results give zeros" begin
        empty_results = typeof(_text_graph_replayed_result([the]))[]
        quality = Mycelia.Rhizomorph.evaluate_generation_quality(
            empty_results, graph; metrics = [:kmer_divergence, :diversity])
        Test.@test quality[:kmer_divergence] == 0.0
        Test.@test quality[:diversity] == 0.0
    end
end

Test.@testset "Depth for every memory profile" begin
    Test.@testset "n-gram graphs" begin
        for profile in (:full, :lightweight, :ultralight)
            graph = Mycelia.Rhizomorph.build_ngram_graph(
                ["abcabcabc", "abcabc"], 3; memory_profile = profile)
            expected = [Mycelia.Rhizomorph.count_evidence(graph[label])
                        for label in MetaGraphsNext.labels(graph)]
            Test.@test sort(expected) == [3, 3, 5]
            gfa = joinpath(mktempdir(), "ngram_$(profile).gfa")
            Mycelia.Rhizomorph.write_gfa_next(graph, gfa)
            Test.@test _text_graph_gfa_depths(gfa) == expected
        end
    end

    Test.@testset "k-mer graphs" begin
        records = [Mycelia.FASTX.FASTA.Record("r1", "ACGTTGCAAC"),
            Mycelia.FASTX.FASTA.Record("r2", "ACGTTGCAAC")]
        for profile in (:full, :lightweight, :ultralight)
            graph = Mycelia.Rhizomorph.build_kmer_graph(
                records, 5; memory_profile = profile)
            expected = [Mycelia.Rhizomorph.count_evidence(graph[label])
                        for label in MetaGraphsNext.labels(graph)]
            Test.@test all(==(2), expected)
            gfa = joinpath(mktempdir(), "kmer_$(profile).gfa")
            Mycelia.Rhizomorph.write_gfa_next(graph, gfa)
            Test.@test _text_graph_gfa_depths(gfa) == expected
        end
    end

    Test.@testset "canonical writer" begin
        records = [Mycelia.FASTX.FASTA.Record("r1", "ACGTTGCAAC"),
            Mycelia.FASTX.FASTA.Record("r2", "ACGTTGCAAC")]
        for profile in (:full, :ultralight)
            graph = Mycelia.Rhizomorph.build_kmer_graph(
                records, 5; mode = :canonical, memory_profile = profile)
            expected = [Mycelia.Rhizomorph.count_evidence(graph[label])
                        for label in MetaGraphsNext.labels(graph)]
            gfa = joinpath(mktempdir(), "canonical_$(profile).gfa")
            Mycelia.Rhizomorph.write_gfa_canonical(graph, gfa)
            Test.@test _text_graph_gfa_depths(gfa) == expected
        end
    end

    Test.@testset "coverage filtering and path support" begin
        # "abc" is observed five times, "bca" and "cab" three times each.
        for profile in (:full, :lightweight, :ultralight)
            graph = Mycelia.Rhizomorph.build_ngram_graph(
                ["abcabcabc", "abcabc"], 3; memory_profile = profile)
            top = Mycelia.Rhizomorph.filter_top_coverage(graph; top_fraction = 0.3)
            Test.@test collect(MetaGraphsNext.labels(top)) == ["abc"]
            Test.@test Mycelia.Rhizomorph.calculate_path_support(
                graph, ["abc", "bca", "cab"]) == 11
        end
    end
end

Test.@testset "Unicode text is indexed by character" begin
    russian = "\u043f\u0440\u0438\u0432\u0435\u0442 \u043c\u0438\u0440"
    chinese = "\u4f60\u597d\u4e16\u754c\u4f60\u597d"

    Test.@testset "incremental n-gram addition" begin
        additions = (
            (:full, Mycelia.Rhizomorph.add_observations_to_ngram_graph!),
            (:lightweight,
                Mycelia.Rhizomorph.add_observations_to_ngram_graph_lightweight!),
            (:ultralight,
                Mycelia.Rhizomorph.add_observations_to_ngram_graph_ultralight!)
        )
        for (profile, add!) in additions
            incremental = Mycelia.Rhizomorph.build_ngram_graph(
                ["hello world"], 3; memory_profile = profile)
            add!(incremental, [russian, chinese, "hi"], 3; dataset_id = "more")
            together = Mycelia.Rhizomorph.build_ngram_graph(
                ["hello world", russian, chinese, "hi"], 3; memory_profile = profile)
            Test.@test Set(MetaGraphsNext.labels(incremental)) ==
                       Set(MetaGraphsNext.labels(together))
            Test.@test Set(MetaGraphsNext.edge_labels(incremental)) ==
                       Set(MetaGraphsNext.edge_labels(together))
            Test.@test all(length(label) == 3
            for label in MetaGraphsNext.labels(incremental))
        end
    end

    Test.@testset "multi-file n-gram graphs accept non-ASCII files in any order" begin
        dir = mktempdir()
        english = joinpath(dir, "en.txt")
        cyrillic = joinpath(dir, "ru.txt")
        write(english, "hello world\n")
        write(cyrillic, russian * "\n")
        forward = Mycelia.Rhizomorph.build_ngram_graph_from_files([english, cyrillic], 3)
        backward = Mycelia.Rhizomorph.build_ngram_graph_from_files([cyrillic, english], 3)
        Test.@test Set(MetaGraphsNext.labels(forward)) ==
                   Set(MetaGraphsNext.labels(backward))
        Test.@test haskey(forward, "\u043f\u0440\u0438")
    end

    Test.@testset "string overlap search" begin
        left = "\u043f\u0440\u0438\u0432\u0435\u0442\u043c\u0438\u0440"
        right = "\u043c\u0438\u0440\u0434\u0440\u0443\u0436\u0431\u0430"
        Test.@test Mycelia.Rhizomorph.find_overlap_length(left, right, 3) == 3
        # An even-length string of two-byte characters used to index mid-character.
        Test.@test Mycelia.Rhizomorph.find_overlap_length(
            "\u0430" * left, right, 3) == 3
        # ASCII behavior is unchanged, including the documented examples.
        Test.@test Mycelia.Rhizomorph.find_overlap_length("ATCGATCG", "TCGATCGA", 3) == 7
        Test.@test Mycelia.Rhizomorph.find_overlap_length("AACGTA", "CGTACC", 3) == 0
        Test.@test Mycelia.Rhizomorph.find_overlap_length("HELLO", "WORLD", 3) == 0
        Test.@test Mycelia.Rhizomorph.find_biosequence_overlap_length(
            Mycelia.BioSequences.LongDNA{4}("ATCGATCG"),
            Mycelia.BioSequences.LongDNA{4}("TCGATCGA"), 3) == 7
    end

    Test.@testset "string overlap graphs" begin
        accented = Mycelia.Rhizomorph.build_string_graph(
            ["h\u00e9llo w\u00f6rld", "w\u00f6rld peace"]; min_overlap = 3)
        Test.@test Graphs.ne(accented.graph) == 1
        Test.@test accented["h\u00e9llo w\u00f6rld", "w\u00f6rld peace"].overlap_length ==
                   5

        cjk = Mycelia.Rhizomorph.build_string_graph(
            ["\u4f60\u597d\u4e16\u754c\u548c", "\u4e16\u754c\u548c\u5e73\u4e07"];
            min_overlap = 3)
        Test.@test Graphs.ne(cjk.graph) == 1
        Test.@test only(MetaGraphsNext.edge_labels(cjk)) ==
                   ("\u4f60\u597d\u4e16\u754c\u548c", "\u4e16\u754c\u548c\u5e73\u4e07")
    end
end
