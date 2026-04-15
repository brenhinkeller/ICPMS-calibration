using HDF5, JSON3

## Read standards
standardnames = ["NISTSRM616", "NISTSRM614", "NISTSRM612", "NISTSRM610",]
standards = Dict{String,Dict{String,Float64}}()
for name in standardnames
    d = Dict{String,Float64}()
    json_string = read("$name.json", String)
    jobj = JSON3.read(json_string)
    for e in jobj.element
        d[e.label] = e.concentration_ppm
        d[e.label*"_sigma"] = e.concentration_ppm_stdev
    end
    standards[name] = d
end

# log = h5read("20260212_synched.h5", "LaserLog")
# data = h5read("20260212_synched.h5", "imported data 1")


using StatGeochemBase
ds = importdataset("20260212_JGordon_DATA.csv", importas=:Tuple)