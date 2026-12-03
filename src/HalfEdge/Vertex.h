/** \file Vertex.h Declarations and definitions for the Vertex class.
    \author Liliya Kharevych
    \date March 2006
*/
#ifndef VERTEX_CM
#define VERTEX_CM
#include "Edge.h"

/** Vertex for the mesh datastructure.
*/
class Vertex
{
private:
   const Vertex& operator=(const Vertex& rhs){ return *this;}
public:

   // pointers for mesh structure
   Edge * edge;

   // geometry data
   Eigen::Vector3d p;
   Eigen::Vector3d n;
   Eigen::Vector3d uv;

   // distinct id
   int ID;

   // to check various iterations
   bool check;

   Vertex (const Eigen::Vector3d & _pos = Eigen::Vector3d(0,0,0)): 
   edge(NULL), p(_pos), uv(0,0,0)
   {
   }

   // Assignment (copy only geometrical information)
   void assignData(const Vertex& rhs){
      if (this != &rhs) {
         p = rhs.p;
         uv = rhs.uv;
      }
   }


   bool isBoundary() {
      return (edge && !edge->face);
   }

  /** The iterator that visits edges or vertices in one ring of the current face in order. */
  class EdgeAroundIterator {
   private:
      Edge * endI;
      Edge * run;

   public:
      EdgeAroundIterator(Edge * e) {
         endI = NULL;
         run = e;
      }
      EdgeAroundIterator& operator++( void ){
         if (!endI) endI = run;
         run = run->pair->next;
         return *this;
      }
      EdgeAroundIterator operator++( int ){
      	 EdgeAroundIterator r = *this; ++*this; return r;
      }

      Edge * edge_out( void ) const { return run; }
      Edge * & edge_out( void )     { return run; }

      Vertex * vertex( void ) const { return run->vertex; }
      Vertex * & vertex( void )     { return run->vertex; }

      bool end(void) { return endI == run;}
   };

   EdgeAroundIterator iterator() {return EdgeAroundIterator(edge);}
   EdgeAroundIterator iterator(Edge * eFrom) {return EdgeAroundIterator(eFrom);}

   int getValence() {
      Vertex::EdgeAroundIterator iter = iterator();
      int res = 0;
      for (; !iter.end(); iter++)
	      res++;
      return res;
   }

   /** The iterator that visits edges or vertices in one ring of the current face in order. */
  class EdgeAroundIteratorCCW {
   private:
      std::vector<Edge*> edgesCW;
      Edge * run;
      Edge * endI;
      int current;
   public:
      EdgeAroundIteratorCCW(Edge * e) {
         for(EdgeAroundIterator iterCW(e) ; !iterCW.end() ; iterCW++) {
            edgesCW.push_back(iterCW.edge_out());
         }
         run = e;
         endI = NULL;
         current = 0;
      }
      EdgeAroundIteratorCCW& operator++( void ){
         if (!endI) endI = run;
         if(current == 0) {
            current = edgesCW.size() - 1;
         } else {
            current--;
         }
         run = edgesCW[current];
         return *this;
      }
      EdgeAroundIteratorCCW operator++( int ){
      	 EdgeAroundIteratorCCW r = *this; ++*this; return r;
      }

      Edge * edge_out( void ) const { return run; }
      Edge * & edge_out( void )     { return run; }

      Vertex * vertex( void ) const { return run->vertex; }
      Vertex * & vertex( void )     { return run->vertex; }

      bool end(void) { return endI == run;}
   };

   /** The fan of the vertex: its outgoing half edges in counterclockwise order. The face of a half edge
       lies to its left, so the step e -> e->next->next->pair crosses one corner, the corner of e->face at
       the vertex. An interior vertex: from its reference edge once around. A boundary vertex: from the
       first outgoing half edge with a face, at one end of the fan, to the boundary edge at the other end
       (Mesh::linkBoundary makes the boundary edge the vertex's edge, so the constructor first steps to the
       other end, clockwise). The first edge of the fan is the reference edge of the vertex. */
   class Fan {
      Edge* first;
   public:
      explicit Fan(Edge* e) : first(e) {
         if (first && !first->face) while (first->pair->face) first = first->pair->next;
      }
      Edge* reference() const { return first; }
      class iterator {
         Edge* e;
         Edge* first;
      public:
         iterator(Edge* e_, Edge* first_) : e(e_), first(first_) {}
         Edge* operator*() const { return e; }
         iterator& operator++() {
            e = e->face ? e->next->next->pair : nullptr;   // past the boundary edge there is no face
            if (e == first) e = nullptr;                    // back at the start after a full turn
            return *this;
         }
         bool operator!=(const iterator& other) const { return e != other.e; }
      };
      iterator begin() const { return iterator(first, first); }
      iterator end() const { return iterator(nullptr, first); }
   };
   Fan fan() { return Fan(edge); }

   EdgeAroundIteratorCCW iteratorCCW() {return EdgeAroundIteratorCCW(edge);}
   EdgeAroundIteratorCCW iteratorCCW(Edge * eFrom) {return EdgeAroundIteratorCCW(eFrom);}
};
#endif

