clear; clc; close all;

%% Loading Data
load('designData.mat');

%% Temperature and Pressure
Tt2 = Tt0;
Pt2 = Pt0 * pi_d;


%% Data Save
save('designData.mat');