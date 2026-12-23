//! Weighted undirected graphs, sparse Laplacians and directed flow networks.
use crate::sparse::Csr;
use petgraph::{
    algo,
    data::Element,
    graph::{DiGraph, NodeIndex, UnGraph},
    visit::EdgeRef,
};
pub type Edge = (usize, usize, f64);
type Node = NodeIndex<usize>;

#[derive(Debug)]
pub struct Network(UnGraph<(), f64, usize>);
impl Network {
    /// Undirected nonnegative weights. Parallel edges are retained.
    pub fn new(n: usize, edges: &[Edge]) -> Result<Self, String> {
        if n == 0 {
            return Err("Empty graph".into());
        }
        let mut g = UnGraph::with_capacity(n, edges.len());
        for _ in 0..n {
            g.add_node(());
        }
        for &(i, j, w) in edges {
            if i >= n || j >= n || i == j || w < 0. || !w.is_finite() {
                return Err("Invalid edge".into());
            }
            g.add_edge(Node::new(i), Node::new(j), w);
        }
        Ok(Self(g))
    }
    pub fn components(&self) -> usize {
        algo::connected_components(&self.0)
    }
    /// Returns None for unreachable vertices.
    pub fn shortest_path(
        &self,
        start: usize,
        end: usize,
    ) -> Result<Option<(f64, Vec<usize>)>, String> {
        if start >= self.0.node_count() || end >= self.0.node_count() {
            return Err("Unknown vertex".into());
        }
        Ok(algo::astar(
            &self.0,
            Node::new(start),
            |v| v.index() == end,
            |e| *e.weight(),
            |_| 0.,
        )
        .map(|(cost, path)| (cost, path.into_iter().map(Node::index).collect())))
    }
    pub fn spanning_forest(&self) -> Vec<Edge> {
        algo::min_spanning_tree(&self.0)
            .filter_map(|e| match e {
                Element::Edge {
                    source,
                    target,
                    weight,
                } => Some((source, target, weight)),
                _ => None,
            })
            .collect()
    }
    /// Maximum cardinality, ignoring weights.
    pub fn matching(&self) -> Vec<(usize, usize)> {
        algo::maximum_matching(&self.0)
            .edges()
            .map(|(i, j)| (i.index(), j.index()))
            .collect()
    }
    /// Greedy degree-first coloring. The number of colors need not be minimal.
    pub fn coloring(&self) -> Vec<usize> {
        let mut order: Vec<_> = self.0.node_indices().collect();
        order.sort_by_cached_key(|&v| std::cmp::Reverse(self.0.neighbors(v).count()));
        let mut colors = vec![usize::MAX; order.len()];
        let mut used = vec![usize::MAX; order.len()];
        for v in order {
            for u in self.0.neighbors(v) {
                let c = colors[u.index()];
                if c != usize::MAX {
                    used[c] = v.index()
                }
            }
            colors[v.index()] = used.iter().position(|&id| id != v.index()).unwrap();
        }
        colors
    }
    /// Weighted graph Laplacian D − A.
    pub fn laplacian(&self) -> Result<Csr, String> {
        let n = self.0.node_count();
        Csr::assemble(
            n,
            n,
            self.0.edge_references().flat_map(|e| {
                let (i, j, w) = (e.source().index(), e.target().index(), *e.weight());
                [(i, i, w), (j, j, w), (i, j, -w), (j, i, -w)]
            }),
        )
    }
}

/// Directed maximum flow, returning total and flow per input edge.
pub fn max_flow(
    n: usize,
    edges: &[(usize, usize, u64)],
    source: usize,
    sink: usize,
) -> Result<(u64, Vec<u64>), String> {
    if source >= n || sink >= n || source == sink {
        return Err("Invalid terminals".into());
    }
    let mut g = DiGraph::with_capacity(n, edges.len());
    for _ in 0..n {
        g.add_node(());
    }
    let mut capacity = 0u64;
    for &(i, j, w) in edges {
        if i >= n || j >= n || i == j {
            return Err("Invalid arc".into());
        }
        if i == source {
            capacity = capacity.checked_add(w).ok_or("Flow overflow")?
        }
        g.add_edge(Node::new(i), Node::new(j), w);
    }
    Ok(algo::dinics(&g, Node::new(source), Node::new(sink)))
}
