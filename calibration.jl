using JSON3, StatGeochemBase, Isoplot, Measurements
using Plots

## Read standards
standardfilenames = ["NISTSRM616", "NISTSRM614", "NISTSRM612", "NISTSRM610",]
standardnames = ["NIST616", "NIST614", "NIST612", "NIST610",]

standards = Dict{String,Dict{String,Float64}}()
for i in eachindex(standardfilenames)
    d = Dict{String,Float64}()
    json_string = read("$(standardfilenames[i]).json", String)
    jobj = JSON3.read(json_string)
    for e in jobj.element
        d[e.label] = e.concentration_ppm
        if !(e.concentration_ppm_stdev > 0)
            # Fall back to 10% relative error if uncertainty is zero or missing
            d[e.label*"_sigma"] = 0.1 * e.concentration_ppm
        else
            # Reported uncertainty
            d[e.label*"_sigma"] = e.concentration_ppm_stdev
        end
    end
    standards[standardnames[i]] = d
end

## --- Read data file

ds = importdataset("20260212_JGordon_DATA.csv", importas=:Tuple)

dselements_cps = filter(x->(contains(String(x), "CPS") & !contains(String(x), "_Error")), keys(ds))
dselements_cps_sigma = filter(x->(contains(String(x), "CPS") & contains(String(x), "_Error")), keys(ds))

dselements_ppm = filter(x->(contains(String(x), "ppm") & !contains(String(x), "_Error") & !contains(String(x), "_LOD")), keys(ds))
dselements_ppm_sigma = filter(x->(contains(String(x), "ppm") & contains(String(x), "_Error")), keys(ds))
dselements_ppm_lod = filter(x->(contains(String(x), "ppm") & contains(String(x), "_LOD")), keys(ds))

nistelements = replace.(String.(dselements_cps), r"[0-9]*_CPS"=>"")

standardrows = contains.(ds.Spot_ID, "NIST")
standardIDs = ds.Spot_ID[standardrows] .|> s -> s[3:end-2]

## --- Plot one element

# elementindex = 24

for elementindex in eachindex(dselements_cps)

    dse = dselements_cps[elementindex]
    dse_sigma = dselements_cps_sigma[elementindex]
    dse_ppm = dselements_ppm[elementindex]
    dse_ppm_sigma = dselements_ppm_sigma[elementindex]
    dse_ppm_lod = dselements_ppm_lod[elementindex]
    ne = nistelements[elementindex]

    y = standardIDs .|> x->standards[x][ne]
    y_sigma = standardIDs .|> x->standards[x][ne*"_sigma"]
    x = ds[dse][standardrows]
    x_sigma = ds[dse_sigma][standardrows]

    # Add a point at 0,0
    push!(y, 0)
    push!(y_sigma, 1)
    push!(x, 0)
    push!(x_sigma, 1)

    h = plot(
        title = ne,
        ylabel="PPM", 
        xlabel="CPS", 
        framestyle=:box,
        # xscale=:log10,
        # yscale=:log10,
    )
    scatter!(h, x, y, xerror=x_sigma, yerror=y_sigma, label = "Data")
    yf = yorkfit(x, x_sigma, y, y_sigma)
    plot!(h, yf, label="York Fit")
    savefig(h, "$(ne)")
    display(h)


    calc_ppm = Isoplot.line.(yf, ds[dse] .± ds[dse_sigma])
    ds[dse_ppm] .= value.(calc_ppm)
    ds[dse_ppm_sigma] .= stdev.(calc_ppm)
end

exportelements = [:Spot_ID, dselements_ppm..., dselements_ppm_sigma...]
exportdataset(ds, exportelements, "processed.csv")

# Consider additional backgrounds subtraction for:
# Cr, K, Fe, 
# Consider possibility of background CPS as a fraction of maximum CPS??

## -- End of File