SWI-Prolog Graphviz layout library

Jan Wielemaker  
SWI-Prolog Solutions b.v.  
The Netherlands  
E-mail: [jan@swi-prolog.org](mailto:jan@swi-prolog.org)

Abstract

This package provides `library(graphviz)`, a binding to the layout part of the [Graphviz](https://graphviz.org) libraries. It lays out a graph given in the DOT language and returns the positions of the nodes and the routes of the edges as a Prolog term. Nothing is rendered: the nodes and labels are drawn by the application, which tells Graphviz only their size. It is used by `library(graphviz_layout)` of XPCE.

# Table of Contents

[1 library(graphviz): Graphviz layout library](#sec:1)

[2 License](#sec:2)

## 1 library(graphviz): Graphviz layout library

This library calls the layout functions of the graphviz libraries. It only uses the layout part of graphviz: there is no rendering and no text layout. It is intended for laying out graphs whose nodes and labels are drawn by the application, which tells graphviz only their size. See `library(graphviz_layout)` of xpce.

If possible, the binding is linked with the dot layout plugin. Other layout plugins are opened when an engine they provide is first used. Graphviz’ own plugin loading, which also loads its text layout and rendering plugins, is used only if no layout plugin was found when the library was built.

\[nondet\]**graphviz_engine**(`?Engine`)  
True if the library can use the layout engine `Engine`. If `Engine` is unbound, enumerate the available engines. This opens all layout plugins that were found when the library was built. Otherwise plugins are only opened if those loaded so far do not provide `Engine`: asking for `dot` does not load the neato plugin and its dependencies.

\[det\]**graphviz_layout_dot**(`+Engine, +Dot, -Layout, -Messages`)  
Lay out `Dot`, a graph in the DOT language as text, using the layout engine `Engine`, normally `dot`. `Layout` is a term

``` code
layout(bb(X0,Y0,X1,Y1), Nodes, Edges, Clusters)
```

in graphviz coordinates: points, with Y growing upwards.

- Nodes is a list of `node(Name, point(X,Y))`, the centre of the node named Name in `Dot`.
- Edges is a list of `edge(Id, Route)`, where Id is the `id` attribute of the edge (an atom, ” if not set) and Route is `route(Points, Start, End, Label)`. Points is the list of control points of a cubic B-spline. Start and End are `none` or the tip of the arrow at that end. Label is `none` or the centre of the label.
- Clusters is a list of `cluster(Name, bb(X0,Y0,X1,Y1), Label)` for the subgraphs whose name starts with `cluster`, outer clusters before the clusters they hold. Label is `none` or the centre of the label.

`Messages` is a string holding the warnings of graphviz.

Errors  
`graphviz(Engine, What, Message)` if the graph cannot be laid out. What is one of `syntax` or `layout`.

## 2 License

The Prolog and C sources of this package are licensed under the Simplified BSD license, as the rest of SWI-Prolog. Graphviz, which it links to, is licensed under the [Eclipse Public License 1.0](https://www.eclipse.org/legal/epl-v10.html). Loading `library(graphviz)` registers this license, such that license/0 reports it.

# Index

?  
[graphviz_engine/1](#graphviz_engine/1)  
[graphviz_layout_dot/4](#graphviz_layout_dot/4)  
license/0  
[2](#idx:license0:1)
