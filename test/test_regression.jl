# Level 1: the reports must match the versioned ones in outputs/ (golden files).
# This shows that nothing changed, not that the values are right.

# Number and contents of the first line that differs, or nothing if both are equal
function first_difference(expected, actual)
    for k in 1:max(length(expected), length(actual))
        a = get(expected, k, "<end of file>")
        b = get(actual,   k, "<end of file>")
        a == b || return (line = k, expected = a, actual = b)
    end
    return nothing
end

@testset "1. regression: $name" for name in (EXAMPLES..., MIXED_EXAMPLE)
    mktempdir() do dir                          # never write to outputs/ during the tests
        report = DS.run_analysis("inputs/$name.toml"; output_dir = dir)
        diff = first_difference(readlines(joinpath(ROOT, "outputs", "$name.txt")),
                                readlines(report))
        @test diff === nothing                  # a failure shows the first different line
    end
end
