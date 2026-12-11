import Pkg
# load package
Pkg.add(["DelimitedFiles"]) # , "Distributions", "Statistics"])
# using Distributions
# using Statistics
using DelimitedFiles

function valid_input(sample_net,sample_tot)
    net_evenodd = abs(sample_net % 2)
    tot_evenodd = abs(sample_tot % 2)
    is_greater = abs(sample_tot) >= abs(sample_net)
    is_equal = net_evenodd == tot_evenodd
    if is_greater &&  is_equal
        return true
    else
        return false
    end
end

function find_valid_pairs(tot_sample_f,net_sample_f,NSampleMax)
    net_valid = zeros(Int64, 0)
    tot_valid = zeros(Int64, 0)
    for i in 1:NDIM
        if i % 100000 == 0
            print(" # pairs found of Nnet/Ntot =", i, " / ", NSampleMax, "\r")
        end
        NDIM_TOT = length(tot_sample_f)
        net = net_sample_f[i]
        for j in 1:NDIM_TOT
            tot = tot_sample_f[j]
            if valid_input(net,tot)
                append!(net_valid, net)
                append!(tot_valid, tot)
                deleteat!(tot_sample_f, j)
                break
            end
        end
        if i == NSampleMax
            break
        end
    end
    return net_valid, tot_valid
end

# load file with net distribution
const particle = ARGS[1]
const sqrts = ARGS[2]

fname_in = "./samples/intermediate_samples_" * particle * "_gcritical-3.0_sqrts-" * sqrts * "_R-9fm.dat"
fname_out = "./samples/particle_samples_" * particle * "_gcritical-3.0_sqrts-" * sqrts * "_R-9fm.dat"

# println(fname_in)
# println(fname_out)

global net_sample = zeros(Int64, 0)
# read in the whole file
# using DelimitedFiles
a = readdlm(fname_in,Int64)
# convert to an array
const NDIM = div(trunc(Int, length(a)), 2) # integer division s
const max_sample = 10000000

net_sample = [a[i, 1] for i in 1:NDIM]
tot_sample = [a[i, 2] for i in 1:NDIM]

# search for valid pair
net_valid, tot_valid = find_valid_pairs(tot_sample,net_sample,max_sample)

const NDIM_REM = trunc(Int, length(net_valid))
open(fname_out, "w") do f
    for i in 1:NDIM_REM
        np = trunc(Int, (0.5 * (tot_valid[i] + net_valid[i])))
        npb = trunc(Int, (0.5 * (tot_valid[i] - net_valid[i])))
        println(f,np, "\t",npb)
    end
end
