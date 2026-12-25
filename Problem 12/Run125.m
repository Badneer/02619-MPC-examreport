function result=Run125(n)
% Problem 12.5. Run125(10) for a short test, Run125 for all 300 samples.
% Checkpoint after each successful step. Move Checkpoint125.mat to restart.
if nargin==0, n=300; end
validateattributes(n,{'numeric'},{'integer','scalar','>=',1,'<=',300});
folder=fileparts(mfilename('fullpath'));
file=fullfile(folder,'Checkpoint125.mat');
d=load(fullfile(folder,'Results123.mat'),'p','cfg','thetaHat','exitflag');
assert(d.exitflag>0,'Check identification exit flag');
r=load(fullfile(fileparts(folder),'Problem 11','Results11.mat'),...
    'flow','measurement','t','ref','results11');
r.t=reshape(r.t,1,[]);
assert(isequal(r.t,0:4:1196) && isequal(size(r.flow),[2 4801]) && ...
    isequal(size(r.measurement),[2 300]) && isequal(size(r.ref),[2 300]));
c=d.cfg; C=c.C; R=c.R; Ts=4; dt=.25; us=[300;300]; base=C*c.x;
assert(c.dt*c.M==Ts && norm(model(c.x,us,d.p),inf)<1e-8);
p=d.p; p.gamma=d.thetaHat(:); % EKF and controller use the identified model
controller=which('Run124');
assert(~isempty(controller),'Put Run124.m beside Run125.m');
signature={d,r.flow,r.measurement,r.ref,fileread(controller),fileread(fullfile(folder,'Run125.m'))};
if isfile(file)
    old=load(file,'s','signature');
    assert(isequaln(signature,old.signature),'Inputs or code changed. Move Checkpoint125.mat before restarting.');
    s=old.s;
else
    s.done=0; s.m=c.x(1:4); s.x=c.x; s.P=c.P; s.warm=[]; s.prev=us;
    s.Z=zeros(2,300); s.Y=s.Z; s.F=s.Z; s.Xhat=zeros(6,300);
    s.sec=zeros(1,300); s.iter=s.sec; s.flag=s.sec; s.retry=s.sec; s.violation=s.sec;
end
fprintf('Completed %d of 300. Requested first %d samples.\n',s.done,n);
for k=s.done+1:n
    % Only two noisy levels reach the estimator. No true disturbances or future targets.
    s.Z(:,k)=C(:,1:4)*s.m-base;
    s.Y(:,k)=s.Z(:,k)+r.measurement(:,k);
    K=(s.P*C')/(C*s.P*C'+R);
    x=s.x+K*(base+s.Y(:,k)-C*s.x);
    T=eye(6)-K*C; P=T*s.P*T'+K*R*K';
    s.Xhat(:,k)=x;
    timer=tic;
    try
        o=Run124(x,s.prev,base+r.ref(:,k),s.warm,d);
    catch err
        if isempty(s.warm) || ~contains(err.message,'NMPC solve failed'), rethrow(err); end
        fprintf('Step %d: retry with constant initial plan\n',k);
        s.retry(k)=1;
        o=Run124(x,s.prev,base+r.ref(:,k),[],d);
    end
    s.sec(k)=toc(timer); s.iter(k)=o.iterations; s.flag(k)=o.exitflag;
    s.violation(k)=o.violation;
    u=o.u; s.F(:,k)=u; s.prev=u; s.warm=o.warm;
    % Nonlinear plant, true fractions, Euler grid and disturbance deviations from Run11.
    for j=1:16
        h=16*(k-1)+j;
        f=model([s.m;d.p.mu+r.flow(:,h)],u,d.p);
        s.m=s.m+dt*f(1:4);
    end
    % Continuous-discrete EKF prior for next sample. Same RK4 as 12.2.
    for j=1:16
        [a,B]=rhs(x,P,u,p);
        [b,D]=rhs(x+dt*a/2,P+dt*B/2,u,p);
        [e,F]=rhs(x+dt*b/2,P+dt*D/2,u,p);
        [g,H]=rhs(x+dt*e,P+dt*F,u,p);
        x=x+dt*(a+2*b+2*e+g)/6;
        P=P+dt*(B+2*D+2*F+H)/6; P=(P+P')/2;
    end
    assert(all(isfinite(x)) && all(x(1:4)>0) && all(s.m>0) && min(eig(P))>=-1e-8);
    s.x=x; s.P=P; s.done=k;
    tmp=[tempname(folder) '.mat']; save(tmp,'s','signature'); movefile(tmp,file,'f');
    if k==1 || mod(k,5)==0 || k==n
        fprintf('%d/%d | %d iterations | %.3f s | approx %.1f min remaining\n',...
            k,n,o.iterations,s.sec(k),mean(s.sec(1:k))*(n-k)/60);
        drawnow
    end
end
idx=1:n; t=r.t(idx); ref=r.ref(:,idx); Z=s.Z(:,idx); U=s.F(:,idx);
moves=diff([us U],1,2);
result=struct('t',t,'ref',ref,'Z',Z,'Y',s.Y(:,idx),'F',U,'moves',moves,...
    'Xhat',s.Xhat(:,idx),'seconds',s.sec(idx),'iterations',s.iter(idx),...
    'exitflag',s.flag(idx),'retry',s.retry(idx),'gamma',p.gamma,'violation',s.violation(idx));
% Same metrics and time window for all controllers, nonlinear plant only.
rows=zeros(7,7); labels=cell(7,1);
for a=1:7
    if a==7
        z=Z; f=U; labels{a}='NMPC';
    else
        i=ceil(a/3); j=mod(a-1,3)+1;
        q=r.results11{i,2,j}; z=q.Z(:,idx); f=q.F(:,idx);
        labels{a}=sprintf('P%d_MPC%d',i+3,j+7);
    end
    du=diff([us f],1,2); excess=max(0,max(z-[1.5;.05],[-1;-.05]-z));
    rows(a,:)=[Ts*sum(abs(z-ref),2)' max(abs(du(:))) max(excess,[],2)' sum(abs(du),2)'];
end
metrics=array2table(rows,'RowNames',labels,'VariableNames',...
    {'IAE1','IAE2','MaxAbsMove','MaxLevelExcess1','MaxLevelExcess2','TV1','TV2'});
result.metrics=metrics; disp(metrics);
fprintf('NMPC solve time mean %.3f s, max %.3f s, over 4 s: %d/%d | max horizon bound violation %.3g\n',...
    mean(result.seconds),max(result.seconds),nnz(result.seconds>Ts),n,max(result.violation));
if n==300
    save(fullfile(folder,'Results125.mat'),'result','metrics');
    writetable(metrics,fullfile(folder,'Comparison125.csv'),'WriteRowNames',true);
else
    fprintf('Partial results only. Run125 without arguments continues to 300.\n');
end
fig=figure('Name','12.5 | Closed-loop NMPC'); tiledlayout(3,2);
for i=1:2
    nexttile(i); plot(t,Z(i,:),'LineWidth',1.25); hold on
    stairs(t,ref(i,:),'k--'); ylabel(sprintf('Tank %d deviation [cm]',i));
    legend('NMPC','Target','Location','best');
    nexttile(i+2); stairs(t,U(i,:)); ylabel(sprintf('F%d [cm^3/s]',i));
    nexttile(i+4); stairs(t,moves(i,:)); yline(10,'r:'); yline(-10,'r:');
    ylabel(sprintf('Change F%d [cm^3/s]',i)); xlabel('Time [s]');
end
for j=1:6
    nexttile(j); grid on; xlim([0 n*Ts]); if n*Ts>480, xline(480,'k:'); end
end
sgtitle('NMPC | Red lines are P9 move limits for comparison only');
if n==300, exportgraphics(fig,fullfile(folder,'ClosedLoop125.png'),'Resolution',180); end
end

function [f,dP]=rhs(x,P,u,p)
[f,A]=model(x,u,p);
dP=A*P+P*A'+p.Q;
end

function [f,A]=model(x,u,p)
m=x(1:4); d=x(5:6); assert(all(m>0),'Tank mass must be positive');
q=p.a*sqrt(2*p.g*m/(p.rho*p.area));
in=[p.gamma.*u+q(3:4);flipud((1-p.gamma).*u)+d];
f=[p.rho*(in-q);p.rate*(p.mu-d)];
if nargout>1
    r=p.rho*q./(2*m);
    A=diag([-r;-p.rate;-p.rate]);
    A(1,3)=r(3); A(2,4)=r(4);
    A(3,5)=p.rho; A(4,6)=p.rho;
end
end
