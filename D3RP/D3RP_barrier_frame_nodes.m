function nodes = D3RP_barrier_frame_nodes(barrier, numNodes)
% Device node (1-based) of every frame node, a row (frame node 1 is at the
% contact).
% pyKROGER: pykroger.d3rp.barrier.frame_nodes
nodes = 1:numNodes;
if strcmp(barrier.side, 'right')
    nodes = fliplr(nodes);
end
end
