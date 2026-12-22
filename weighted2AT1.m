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
% Linear fit using the half-angle tangent linearisation of the Ernst.
% If all TRs are equal, A and T1 are obtained without the short TR
% approximation (Eqs (4) and (9) of Helms et al.). Otherwise, the
% linearisation assuming short TR from Eq (20) is used.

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

%% If all TRs are equal, exact T1 computed
% The fitted slope is TR/rho, with rho = 2*tanh(R1*TR/2) (it is equal to T1
% only if R1*TR is small). If all TRs are equal, rho is the same for all
% contrasts, so T1 can be obtained from the slope without approximation.
% Otherwise, the slope is used as T1.
TR = [weightedStructs.TR];
if all(TR == TR(1))
    q = TR(1)./(2*t1);      % = tanh(R1*TR/2)
    q(abs(q)>=1) = nan;     % no valid solution
    t1 = TR(1)./(2*atanh(q));
end

%% Output
A=nan(dim);
A(mask)=a;

T1=nan(dim);
T1(mask)=t1;

end
