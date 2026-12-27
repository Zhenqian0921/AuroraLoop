function s=M01(N,omitHalf)
% 10 mm 铝板，节点位于体心。第二参数仅供反例实验。
if nargin<1, N=5; end
if nargin<2, omitHalf=false; end
validateattributes(N,{'numeric'},{'scalar','integer','>=',2})
dx=.01/N; A=.01; k=167; h=5000; Q=1000;
s.G=k*A/dx;
s.Gb=A/(1/h+(~omitHalf)*dx/(2*k));
K=s.G*lineK(N); K(N,N)=K(N,N)+s.Gb;
b=zeros(N,1); b(1)=Q; b(N)=40*s.Gb;
s.T=K\b;
s.x=((1:N)'-.5)*dx;
s.surface=[s.T(1)+Q/(2*s.G),s.T(end)-(~omitHalf)*Q/(2*s.G)];
s.balance=s.Gb*(s.T(end)-40)-Q;
end
