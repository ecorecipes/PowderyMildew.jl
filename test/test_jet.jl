using JET
using PowderyMildew
using Test

@testset "JET static analysis" begin
    JET.test_package(PowderyMildew; target_modules = (PowderyMildew,), toplevel_logger = nothing)
end
