function [inputDistribution] = DSSMDefineDistribution()


% Create the normal distribution object
inputDistribution = makedist('Beta', 'a', 0.9, 'b', 0.5);
% inputDistribution = makedist('Beta', 'a', 0.1, 'b', 0.9);
% inputDistribution = makedist('Beta', 'a', 0.3, 'b', 0.6);
% inputDistribution = makedist('Beta', 'a', 0.5, 'b', 0.5);
end