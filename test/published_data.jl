# Test cases and values published by Serra et al. (2016):
# inputs from Table 1, collision probabilities to 4 significant digits from
# Table 3 (Chan's cases 1-12: their reference, computed by NASA with Foster's
# method, and the columns for Chan's and Alfano's methods) and Table 5
# (Alfano's cases 3 and 5: Serra's series, and the Monte Carlo reference of
# Alfano 2009). Lengths in metres.

const SERRA_TABLE1 = [
    # name, σx, σy, R, xm, ym
    ("Chan 1", 50.0, 25.0, 5.0, 10.0, 0.0),
    ("Chan 2", 50.0, 25.0, 5.0, 0.0, 10.0),
    ("Chan 3", 75.0, 25.0, 5.0, 10.0, 0.0),
    ("Chan 4", 75.0, 25.0, 5.0, 0.0, 10.0),
    ("Chan 5", 3000.0, 1000.0, 10.0, 1000.0, 0.0),
    ("Chan 6", 3000.0, 1000.0, 10.0, 0.0, 1000.0),
    ("Chan 7", 3000.0, 1000.0, 10.0, 10000.0, 0.0),
    ("Chan 8", 3000.0, 1000.0, 10.0, 0.0, 10000.0),
    ("Chan 9", 10000.0, 1000.0, 10.0, 10000.0, 0.0),
    ("Chan 10", 10000.0, 1000.0, 10.0, 0.0, 10000.0),
    ("Chan 11", 3000.0, 1000.0, 50.0, 5000.0, 0.0),
    ("Chan 12", 3000.0, 1000.0, 50.0, 0.0, 5000.0),
    ("Alfano 3", 114.2585190378857, 1.410183033040157, 15.0, 0.159164620813659, -3.887207383647396),
    ("Alfano 5", 177.8109003935867, 0.037327944173609, 10.0, 2.123006718041866, -1.221789517557463),
]

# Table 3: reference, Chan's method, Alfano's method.
const SERRA_TABLE3 = Dict(
    "Chan 1" => (9.742e-3, 9.754e-3, 9.742e-3),
    "Chan 2" => (9.181e-3, 9.189e-3, 9.181e-3),
    "Chan 3" => (6.571e-3, 6.586e-3, 6.571e-3),
    "Chan 4" => (6.125e-3, 6.135e-3, 6.125e-3),
    "Chan 5" => (1.577e-5, 1.577e-5, 1.577e-5),
    "Chan 6" => (1.011e-5, 1.011e-5, 1.011e-5),
    "Chan 7" => (6.443e-8, 6.443e-8, 6.443e-8),
    "Chan 8" => (3.219e-27, 3.216e-27, 0.0),
    "Chan 9" => (3.033e-6, 3.033e-6, 3.033e-6),
    "Chan 10" => (9.656e-28, 9.645e-28, 0.0),
    "Chan 11" => (1.039e-4, 1.039e-4, 1.039e-4),
    "Chan 12" => (1.564e-9, 1.556e-9, 1.564e-9),
)

# Table 5: Serra's series (their Algorithm 2), and the Monte Carlo reference.
const SERRA_TABLE5 = Dict(
    "Alfano 3" => (1.0038e-1, 1.0085e-1),
    "Alfano 5" => (4.4509e-2, 4.4499e-2),
)

published_encounter(name) = begin
    c = SERRA_TABLE1[findfirst(r -> r[1] == name, SERRA_TABLE1)]
    Encounter2D(c[5], c[6], c[2], c[3], c[4])
end
