% analyse:  unmix subroutine to analyse data for principal component decomposition
%
%   [X,DGN] = analyse(X,DGN)
%
%   The routine performs principal component analysis (PCA) to prepare reduction 
%   dimensionality. The PCA employs singular value decomposition on data
%   that is centred (reduced by mean) and weighted by variable-wise
%   variances. Key outputs of PCA, including principal component vectors,
%   cumulative variances, and goodness of fit coefficients are calculated
%   for any applicable (p-1)-dimensional reduced data space and passed back
%   in the diagnostics structure.
%
%   X      : input unprocessed data in FCM space
%   DGN    : input structure containing data diagnostics
%
%   X      : output sum-normalised data in FCM space
%   DGN    : output structure with added PCA and projections diagnostics
%
% created  : 2020-05-05  Tobias Keller, University of Glasgow
% license  : GNU General Public License v3.0


function  [X,DGN] = analyse(X,DGN)
% store variable-wise descriptive statistics for sum-normalised data
DGN.minX  = min(X);
DGN.maxX  = max(X);
DGN.meanX = mean(X);
DGN.mednX = median(X);
DGN.stdvX = std(X);

%% Apply chosen Normalisation 

% Transform data: space choice

 if strcmp(DGN.space, 'log')
        fprintf(' → Log space (log(X))\n');
        Xs = log(X);                    
    else
        fprintf(' → Linear space\n');
        Xs = X;
 end

% Weighting / scaling choice

    if strcmp(DGN.weight, 'std')
        fprintf(' → Weighted by column standard deviation (VariableWeights=variance)\n');
        DGN.Xmean = mean(Xs,1);
        DGN.Xstd  = std(Xs,0,1);
        Xs = (Xs - DGN.Xmean) ./ DGN.Xstd;
        [PC_C, PC_A, PC_V] = pca(Xs,'Algorithm','svd','Centered','on','VariableWeights','variance');

    else
        fprintf(' → Constant weighting (no extra scaling)\n');
        DGN.Xmean = mean(Xs,1);
        [PC_C, PC_A, PC_V] = pca(Xs, 'Algorithm','svd', 'Centered','on');
    end


DGN.PC = PC_C.';
DGN.PA = PC_A;
DGN.PV = PC_V;
DGN.CV = cumsum(PC_V./sum(PC_V));

for p  = 2:DGN.n+1

    % Back transform  

    if strcmp(DGN.weight,'std')
        Xp = (DGN.PA(:,1:p-1) * DGN.PC(1:p-1,:)).* DGN.Xstd + DGN.Xmean;
    else
        Xp = (DGN.PA(:,1:p-1) * DGN.PC(1:p-1,:))+ DGN.Xmean;
    end

    % Log transform  

    if strcmp(DGN.space,'log')
        Xp = exp(Xp);
    end

    Xp = Xp ./ sum(Xp, 2);                  

    DGN.CD(:, p-1) = 1 - std(Xp - X).^2 ./ std(X).^2;
    
end

DGN.CS = (DGN.CV + mean(DGN.CD).')/2;

end  % end function


