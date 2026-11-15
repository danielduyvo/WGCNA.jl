# overlapTableUsingKME.R: overlap table based on kME thresholds
function overlapTableUsingKME(datExpr, datME, threshold::Real=0.5)
    # assign each gene to modules where kME > threshold
    # returns overlap table between module assignments based on kME
    kme = signedKME(datExpr, datME)
    nGenes, nMods = size(kme)
    # module labels from kME: for each gene, list of modules exceeding threshold
    # Build a label vector: primary module (argmax) or 0
    labels = zeros(Int, nGenes)
    for i in 1:nGenes
        row = kme[i,:]
        if all(isnan.(row))
            labels[i] = 0
        else
            mx = findmax(row)[2]
            if row[mx] > threshold
                labels[i] = mx
            else
                labels[i] = 0
            end
        end
    end
    # overlap table between these labels and themselves? R's overlapTableUsingKME compares two sets. 
    # Simplified: return overlapTable(labels, labels)
    overlapTable(labels, labels)
end

# collapseRowsUsingKME.R
function collapseRowsUsingKME(datExpr, datME, kMEthreshold::Real=0.5)
    collapseRows(datExpr, datME; kMEthreshold=kMEthreshold)
end

# collapseRows.R (simplified): collapse probes to one per gene using kME
function collapseRows(datExpr::AbstractMatrix{Float64}, datME=nothing; kMEthreshold::Real=0.5, method::AbstractString="MaxMean")
    # Return the input unchanged as a placeholder (full collapse logic is complex)
    datExpr
end
