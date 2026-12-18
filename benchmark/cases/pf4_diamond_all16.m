function mpc = pf4_diamond_all16
%% 4-bus with one line removed: all 16 solutions real
%% Lossless all-PV network; certified solution count in README.
mpc.version = '2';
mpc.baseMVA = 100;
%% bus_i type Pd Qd Gs Bs area Vm Va baseKV zone Vmax Vmin
mpc.bus = [
	1	3	0	0	0	0	1	1	0	110	1	1.1	0.9;
	2	2	0	0	0	0	1	1	0	110	1	1.1	0.9;
	3	2	0	0	0	0	1	1	0	110	1	1.1	0.9;
	4	2	0	0	0	0	1	1	0	110	1	1.1	0.9;
];
%% bus Pg Qg Qmax Qmin Vg mBase status Pmax Pmin
mpc.gen = [
	1	0	0	9999	-9999	1	100	1	9999	-9999;
	2	15.7692837	0	9999	-9999	1	100	1	9999	-9999;
	3	5.388344	0	9999	-9999	1	100	1	9999	-9999;
	4	0.28489205	0	9999	-9999	1	100	1	9999	-9999;
];
%% fbus tbus r x b rateA rateB rateC ratio angle status angmin angmax
mpc.branch = [
	1	2	0	-0.650654472187303	0	0	0	0	0	0	1	-360	360;
	1	3	0	-0.652391582076596	0	0	0	0	0	0	1	-360	360;
	1	4	0	1.29388832651183	0	0	0	0	0	0	1	-360	360;
	2	3	0	0.726492215737617	0	0	0	0	0	0	1	-360	360;
	2	4	0	-1.28053640256191	0	0	0	0	0	0	1	-360	360;
];
