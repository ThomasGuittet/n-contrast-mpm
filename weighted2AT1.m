% array of weighted data structs:
%   weighted.data
%   weighted.fa
%   weighted.TR
%
% Linear fit performed using linearisation assuming short
% TR from Eq (20) of Helms, et al. (2011),
% "Identification of signal bias in the variable flip angle
% method by linear display of the algebraic ernst equation",
% Magn. Reson. Med., https://doi.org/10.1002/mrm.22849
% Added: 
% If all TRs are equal, or integer multiples of the shortest TR, A and T1
% are obtained without the short TR approximation (Eqs (4) and (9) of Helms
% et al.). See also Monti, et al. (2021), "RESUME^N: A flexible class of
% multi-parameter qMRI protocols", Phys. Med.,
% https://doi.org/10.1016/j.ejmp.2021.04.005
% Otherwise, the linearisation assuming short TR from Eq (20) of Helms et
% al. is used.

function [A,T1]=weighted2AT1(weightedStructs,relativeB1,mask)

if ~exist('relativeB1','var') || isempty(relativeB1)
    relativeB1=1;
end

dim = size(weightedStructs(1).data);

if ~exist('mask','var') || isempty(mask)
    mask = true(dim);
end

Nvoxels=nnz(mask);
Nweighted=numel(weightedStructs);

%% Build design matrix
y=[];
D=[];
for w=1:Nweighted
    weighted = weightedStructs(w);
    
    t=2*tan(relativeB1.*weighted.fa/2);
    
    y=[y,weighted.data(:)./t(:)];                  %#ok<AGROW>
    D=[D,-weighted.data(:).*t(:)/(2*weighted.TR)]; %#ok<AGROW>
end

y=y(mask,:);
D=D(mask,:);

%% Solve for R2s and coefficients
a=zeros(Nvoxels,1);
t1=zeros(Nvoxels,1);
parfor n=1:Nvoxels
    b=y(n,:)/[ones(1,Nweighted);D(n,:)];
    a(n)=b(1);
    t1(n)=b(2);
end

%% Exact T1 if the TRs are equal or integer multiples of the shortest TR
% The fitted slope is TR/rho, with rho = 2*tanh(R1*TR/2) (it is equal to T1
% only if R1*TR is small). If all TRs are equal, rho is the same for all
% contrasts, so T1 can be obtained from the slope without approximation.
% For other TRs, the slope is used as T1.
TR = [weightedStructs.TR];
if all(TR == TR(1))
    q = TR(1)./(2*t1);      % = tanh(R1*TR/2)
    q(abs(q)>=1) = nan;     % no valid solution
    t1 = TR(1)./(2*atanh(q));

elseif all(abs(TR./min(TR) - round(TR./min(TR))) < 1e-6)
    
% The TRs are integer multiples of the shortest TR (TR0). R1 is the same
% for all contrasts, but rho = 2*tanh(R1*TR/2) (Eq (4) of Helms et al.)
% depends on TR, so it differs between contrasts. Starting from the short TR solution,
% R1 is refined by Gauss-Newton iterations on Eq (9) of Helms et al., with
% the exact rho of each contrast (Eq (4) of Helms et al.).
% For two contrasts (TR0 and N*TR0), this gives the same R1 as solving
% Eq (13) of Monti et al. (2021) for E1 and using R1 = -log(E1)/TR0
% (Eq (17)), but it also works for more than two contrasts.
    R = 1./t1;
    for it = 1:20
        rho = 2*tanh(R.*TR/2);
        e   = y - D.*TR./rho;                       
        J   = D.*TR.^2.*(1-rho.^2/4)./rho.^2;      
        e   = e - mean(e,2);
        J   = J - mean(J,2);
        dR  = -sum(e.*J,2)./sum(J.^2,2);
        R   = R + dR;
    end
    anew   = mean(y - D.*TR./(2*tanh(R.*TR/2)),2);
    ok     = abs(dR) < 1e-8*R;     
    a(ok)  = anew(ok);
    t1(ok) = 1./R(ok);
end

%% Output
A=nan(dim);
A(mask)=a;

T1=nan(dim);
T1(mask)=t1;

end
