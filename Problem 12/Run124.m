function out=Run124(xhat,previous,reference,guess,data)
% Problem 12.4. Run124() runs one NMPC design test. Optimization Toolbox.
demo=nargin==0;
folder=fileparts(mfilename('fullpath'));
if nargin<5
    data=load(fullfile(folder,'Results123.mat'),'thetaHat','p','cfg','exitflag');
end
assert(data.exitflag>0 && numel(data.thetaHat)==2,'Check Run123_fixed convergence');
p=data.p; p.gamma=data.thetaHat(:);
assert(all(p.gamma>0 & p.gamma<1));
C=data.cfg.C; Ts=data.cfg.M*data.cfg.dt; N=60;
nom=[300;300]; low=0; high=500;
if demo
    % Nominal posterior, equivalent to zero innovation at initial equilibrium.
    xhat=data.cfg.x; previous=nom; reference=C*xhat+[2;0];
end
if nargin<4 || isempty(guess), guess=repmat(previous(:),1,N); end
xhat=xhat(:); previous=previous(:);
assert(numel(xhat)==6 && all(isfinite(xhat)) && all(xhat(1:4)>0));
assert(numel(previous)==2 && all(previous>=low & previous<=high));
if numel(reference)==2, reference=repmat(reference(:),1,N); end
assert(isequal(size(reference),[2 N]) && all(isfinite(reference(:))));
assert(numel(guess)==2*N && all(isfinite(guess(:))));
v0=min(high,max(low,guess(:)));
B=p.rho*[diag(p.gamma);flipud(diag(1-p.gamma));zeros(2)];
fun=@(v) shooting(v,xhat,previous,reference,p,C,B,Ts,nom);
[J0,g0]=fun(v0);
if demo
    % Central directional differences at nonuniform flows.
    z=v0+5*sin((1:2*N)'); [~,grad]=fun(z);
    for j=1:3
        d=cos((1:2*N)'*(.013*j)); d=d/norm(d); h=1e-3;
        fd=(fun(z+h*d)-fun(z-h*d))/(2*h);
        assert(abs(fd-grad'*d)<1e-5*max(1,abs(fd)),'Gradient check failed');
    end
end
assert(isfinite(J0) && all(isfinite(g0)));
opts=optimoptions('fmincon','Algorithm','sqp','Display','off',...
    'SpecifyObjectiveGradient',true,'MaxIterations',200,'OptimalityTolerance',1e-6);
% Optimize deviations scaled by 20 cm^3/s for SQP conditioning.
scale=20;
[v,J,flag,info]=fmincon(@(w) scaled(w,fun,v0,scale),zeros(size(v0)),...
    [],[],[],[],(low-v0)/scale,(high-v0)/scale,[],opts);
v=v0+scale*v;
assert(flag>0 && isfinite(J) && J<=J0+1e-7,'NMPC solve failed, exit flag %d',flag);
[~,g,Y,X]=fun(v); U=reshape(v,2,N); moves=diff([previous U],1,2);
violation=max([0;low-v;v-high]);
assert(violation<1e-6 && all(X(1:4,:)>0,'all'));
out=struct('u',U(:,1),'U',U,'warm',U(:,[2:end end]),'Y',Y,'X',X,...
    'J',J,'J0',J0,'exitflag',flag,'iterations',info.iterations,'gamma',p.gamma,...
    'maxMove',max(abs(moves(:))),'violation',violation,'moves',moves,...
    'projectedGrad',norm(v-min(high,max(low,v-g)),inf),'reference',reference,'Ts',Ts);
if ~demo, return; end
fprintf('Flag %d | iterations %d | J %.6f -> %.6f | projected gradient %.3g\n',flag,info.iterations,J0,J,out.projectedGrad);
fprintf('First flows %.3f, %.3f cm^3/s | max move %.3f | bound violation %.2g\n',out.u(1),out.u(2),out.maxMove,violation);
save(fullfile(folder,'Results124.mat'),'out');
figure('Name','12.4 | Single NMPC prediction'); tiledlayout(3,2);
base=C*data.cfg.x; t=(0:N)*Ts;
for i=1:2
    nexttile(i); plot(t,C(i,:)*X-base(i),'LineWidth',1.4); hold on
    stairs(t,[reference(i,1) reference(i,:)]-base(i),'k--'); grid on
    ylabel(sprintf('Tank %d deviation [cm]',i)); legend('NMPC','Target','Location','best');
    nexttile(i+2); stairs(t,U(i,[1:end end]),'LineWidth',1.4); grid on
    ylabel(sprintf('F%d [cm^3/s]',i));
    nexttile(i+4); stairs(t,moves(i,[1:end end]),'LineWidth',1.4); grid on
    yline(10,'r:'); yline(-10,'r:'); ylabel(sprintf('Change F%d [cm^3/s]',i)); xlabel('Time [s]');
end
sgtitle('12.4 | Dotted lines show P9 move limits for comparison only');
end

function [J,g]=scaled(w,fun,v0,s)
[J,g]=fun(v0+s*w); g=s*g;
end

function [J,g,Y,X]=shooting(v,x,prev,R,p,C,B,Ts,nom)
U=reshape(v,2,[]); N=size(U,2); X=zeros(6,N+1); X(:,1)=x;
D=zeros(6,8,N); I=[eye(6) zeros(6,2)];
% RK4 for the conditional drift and its exact discrete sensitivities.
for k=1:N
    u=U(:,k);
    [a,A]=stage(x,u,I,p,B);
    [b,H]=stage(x+Ts*a/2,u,I+Ts*A/2,p,B);
    [c,K]=stage(x+Ts*b/2,u,I+Ts*H/2,p,B);
    [d,L]=stage(x+Ts*c,u,I+Ts*K,p,B);
    x=x+Ts*(a+2*b+2*c+d)/6;
    assert(all(x(1:4)>0),'Invalid predicted mass');
    X(:,k+1)=x; D(:,:,k)=I+Ts*(A+2*H+2*K+L)/6;
end
Y=C*X(:,2:end); E=Y-R; V=U-nom; M=diff([prev U],1,2);
% Squared weight factors match Run10 and Run11.
J=.5*(sum(E(:).^2)+.01^2*sum(V(:).^2)+.1^2*sum(M(:).^2));
G=.01^2*V+.1^2*(M-[M(:,2:end) zeros(2,1)]);
lambda=zeros(6,1);
for k=N:-1:1
    z=D(:,:,k)'*(lambda+C'*E(:,k));
    G(:,k)=G(:,k)+z(7:8); lambda=z(1:6);
end
g=G(:);
end

function [f,F]=stage(x,u,S,p,B)
m=x(1:4); assert(all(m>0),'Invalid RK4 stage mass');
q=p.a*sqrt(2*p.g*m/(p.rho*p.area));
f=B*u+[p.rho*([q(3:4);x(5:6)]-q);p.rate*(p.mu-x(5:6))];
r=p.rho*q./(2*m);
A=diag([-r;-p.rate;-p.rate]); A(1,3)=r(3); A(2,4)=r(4);
A(3,5)=p.rho; A(4,6)=p.rho;
F=A*S; F(:,7:8)=F(:,7:8)+B;
end
