#pragma once
/*
	The intrinsic connection of Part III of fembasic2d.pdf: everything the finite element method needs, computed from
	the edge lengths of the mesh alone. No normal, no rotor of space, no position in R^3 enters the computation; the
	positions are read once, to measure the lengths (Section 20), and once more at the end, to draw the result.

	Conventions are those of HalfEdge/: a half edge points away from its vertex (e->vertex is its origin), the face
	of a half edge lies to its left, and e->pair->next is the next outgoing half edge clockwise around the origin.

	Every function names the section and equation of the text it implements.
*/
#include <cmath>
#include <complex>
#include <map>
#include <vector>
#include <Eigen/Dense>
#include "HalfEdge/Mesh.h"

namespace intrinsic {

using Complex = std::complex<double>;
using Vec2 = Eigen::Vector2d;

/// The three vertices of a face, counterclockwise, and the three half edges leaving them inside the face:
/// h[a] goes from v[a] to v[a+1].
inline void faceCorners(const Face& f, Vertex* v[3], Edge* h[3]) {
	h[0] = f.edge; h[1] = f.edge->next; h[2] = f.edge->next->next;
	for (int a = 0; a < 3; ++a) v[a] = h[a]->vertex;
}

/// The reference triangle of Part I (Section 12.1): its vertices and the gradients
/// of its shape functions (eq. shape_gradients). Each face is its image under M.
inline const Vec2 refVertex[3] = { Vec2(0, 0), Vec2(1, 0), Vec2(0, 1) };
inline const Vec2 refGrad[3] = { Vec2(-1, -1), Vec2(1, 0), Vec2(0, 1) };

/// The determinant of the columns p, q: twice the signed area they span.
inline double cross(const Vec2& p, const Vec2& q) { return p.x()*q.y() - p.y()*q.x(); }

/// What the method needs of one face, from its lengths (Section 20).
struct FaceGeometry {
	double length[3];   // length[a] = |h[a]|, the edge from v[a] to v[a+1]
	double angle[3];    // the corner angle at v[a]
	double area;        // A_f = det(M) / 2 (eq. face_area)
	Eigen::Matrix2d M;  // reference triangle -> plane of the face (eq. face_map)
	Vec2 x[3];          // x[a] = M refVertex[a], the layout (eq. layout)
	Vec2 grad[3];       // grad[a] = M^-T refGrad[a] (eq. intrinsic_gradient)
	double edgeAngle[3];// direction of h[a] from the x axis (eq. edge_angle)
	Complex rho[3];     // the connection from the plane of v[a] into the face, e^{T rho_a^f} (eq. intrinsic_rho)
};

/// What the method needs of one vertex (Section 21).
struct VertexGeometry {
	double totalAngle;  // Theta_i, the sum of the corner angles at the vertex
	double scale;       // s_i = 2 pi / Theta_i for an interior vertex, 1 at the boundary (eq. scale)
	bool boundary;
};

struct Geometry {
	std::vector<FaceGeometry> faces;
	std::vector<VertexGeometry> vertices;
	std::map<const Edge*, double> outAngle;   // the cone angle theta of every outgoing half edge (eq. cone_angle)
};

/// Section 29: a face from its three lengths, through the matrix M.
inline void layOut(FaceGeometry& g) {
	const double l01 = g.length[0], l12 = g.length[1], l20 = g.length[2];
	// the metric of the face, its Gram matrix (eq. gram)
	Eigen::Matrix2d G;
	G << l01 * l01, 0.5 * (l01 * l01 + l20 * l20 - l12 * l12),
	     0.5 * (l01 * l01 + l20 * l20 - l12 * l12), l20 * l20;
	// M upper triangular with M^T M = G (eq. face_map_entries)
	const double m11 = std::sqrt(G(0, 0));
	const double m12 = G(0, 1) / m11;
	const double m22 = std::sqrt(std::max(0.0, G(1, 1) - m12 * m12));
	g.M << m11, m12,
	       0.0, m22;
	// the rest from M (eqs. face_area, layout, intrinsic_gradient)
	g.area = 0.5 * g.M.determinant();
	const Eigen::Matrix2d MinvT = g.M.inverse().transpose();
	for (int a = 0; a < 3; ++a) {
		g.x[a] = g.M * refVertex[a];
		g.grad[a] = MinvT * refGrad[a];
	}
	// edge directions and corner angles (eqs. edge_angle, corner_angle)
	for (int a = 0; a < 3; ++a) {
		const Vec2 out = g.M * (refVertex[(a + 1) % 3] - refVertex[a]);
		const Vec2 back = g.M * (refVertex[(a + 2) % 3] - refVertex[a]);
		g.edgeAngle[a] = std::atan2(out.y(), out.x());
		g.angle[a] = std::atan2(cross(out, back), out.dot(back));
	}
}

/// Sections 20 to 22: the whole intrinsic geometry. The positions are used only to measure the edge lengths.
inline Geometry compute(Mesh& mesh) {
	Geometry G;
	G.faces.resize(mesh.numFaces());
	for (Face& f : mesh.getFaces()) {
		Vertex* v[3];
		Edge* h[3];
		faceCorners(f, v, h);
		for (int a = 0; a < 3; ++a) G.faces[f.ID].length[a] = (v[(a + 1) % 3]->p - v[a]->p).norm();   // the only use of p
		layOut(G.faces[f.ID]);
	}
	// the corner angle of the face to the left of an outgoing half edge, at its origin
	auto angleAtOrigin = [&](const Edge* e) {
		Vertex* v[3];
		Edge* h[3];
		faceCorners(*e->face, v, h);
		for (int a = 0; a < 3; ++a) if (h[a] == e) return G.faces[e->face->ID].angle[a];
		return 0.0;
	};
	// Section 21: walk clockwise around each vertex from its reference edge, accumulating the cone angle
	G.vertices.resize(mesh.numVertices());
	for (Vertex& vi : mesh.getVertices()) {
		const Edge* e = vi.edge;
		double theta = 0.0;
		G.outAngle[e] = theta;
		bool boundary = false;
		while (true) {
			const Edge* pair = e->pair;
			if (!pair->face) { boundary = true; break; }   // past the last face of a boundary vertex
			const Edge* next = pair->next;                  // the next outgoing half edge, clockwise
			theta -= angleAtOrigin(next);                    // the face between e and next lies to the left of next
			if (next == vi.edge) break;
			G.outAngle[next] = theta;
			e = next;
		}
		VertexGeometry& g = G.vertices[vi.ID];
		g.totalAngle = -theta;
		g.boundary = boundary || !vi.edge->face;
		g.scale = g.boundary ? 1.0 : 2.0 * M_PI / g.totalAngle;
	}
	// eq. intrinsic_rho: compare the bisector of each corner in the face and in the plane of the vertex
	for (Face& f : mesh.getFaces()) {
		Vertex* v[3];
		Edge* h[3];
		faceCorners(f, v, h);
		FaceGeometry& g = G.faces[f.ID];
		for (int a = 0; a < 3; ++a) {
			const double s = G.vertices[v[a]->ID].scale;
			const double theta = G.outAngle.at(h[a]);   // the corner spans [theta, theta + angle] in the cone
			const double inFace = g.edgeAngle[a] + 0.5 * g.angle[a];
			const double inVertex = s * (theta + 0.5 * g.angle[a]);
			g.rho[a] = std::polar(1.0, inFace - inVertex);
		}
	}
	return G;
}

/// Section 23, drawing the result: the unit vector of R^3 that the spinor coordinate z at vertex i points to. The
/// direction of z in the plane of the vertex is the cone angle arg(z) / s_i; it is drawn in the face whose corner
/// contains that angle, turned from the face's first edge by the remaining angle.
inline Eigen::Vector3d lift(Mesh& mesh, const Geometry& G, int i, Complex z) {
	Vertex& vi = mesh.vertexAt(i);
	const VertexGeometry& gv = G.vertices[i];
	double c = std::arg(z) / gv.scale;   // the cone angle, in (-Theta, Theta) for an interior vertex
	if (!gv.boundary && c > 0) c -= gv.totalAngle;   // the corners cover [-Theta, 0]
	const Edge* best = nullptr;
	double bestDistance = 1e300;
	for (Vertex::EdgeAroundIterator it = vi.iterator(); !it.end(); it++) {
		const Edge* e = it.edge_out();
		if (!e->face) continue;
		Vertex* v[3];
		Edge* h[3];
		faceCorners(*e->face, v, h);
		int a = 0;
		while (h[a] != e) ++a;
		const double from = G.outAngle.at(e), to = from + G.faces[e->face->ID].angle[a];
		const double distance = c < from ? from - c : c > to ? c - to : 0.0;
		if (distance < bestDistance) { bestDistance = distance; best = e; }
	}
	const Eigen::Vector3d p0 = best->vertex->p, p1 = best->pair->vertex->p, p2 = best->next->next->vertex->p;
	const Eigen::Vector3d n = (p1 - p0).cross(p2 - p0).normalized();
	const Eigen::Vector3d edge = (p1 - p0).normalized();
	const double turn = c - G.outAngle.at(best);
	return std::cos(turn) * edge + std::sin(turn) * n.cross(edge);
}

}   // namespace intrinsic
