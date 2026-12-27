#define NMAXVPOINTS 40000
#define NMAXEVENTS 80000
#define NMAXVPERCELL 50

/* forward declation of structures */
typedef struct t_point t_point;
typedef struct t_fortune_event t_fortune_event;
typedef struct t_beachline t_beachline;
typedef struct t_half_edge t_half_edge;
typedef struct t_vvertex t_vvertex;
typedef struct t_voronoi_cell t_voronoi_cell;

struct t_point 
{
    double xc, yc;     /* point in R^2, e.g. for Poisson disc generation */
    int site;          /* number of site, for monitoring */
};

/* events for event queue */
struct t_fortune_event
{
    short int active;  /* 1 if event is active */
    int event;         /* number of event, for monitoring */
    struct t_fortune_event *pprev, *pnext;  /* pointers to previous and next event */
    short int type;    /* 0 for site event, 1 for circle event */
    t_point *pp1, *pp2, *pp3;   /* pointers to points associated with event */
    t_beachline *parc1, *parc2, *parc3;  /* pntrs to arcs in beachline associated with event */
    t_vvertex *pvertex;  /* pointer to Voronoi vertex associated with event */
    double x, y;       /* coordinates of point */
    double xc, yc;     /* coordinates of Voronoi vertex */
};

/* beach line */
struct t_beachline 
{
    short int active;  /* 1 if arc is active */
    int arc;           /* number of arc, for monitoring */
    struct t_beachline *pprev, *pnext; /* pointers to previous and next arcs */
    struct t_beachline *pnext_same; /* pointer to next arc with same vertex */
    t_point *psite;    /* pointer to point creating arc */
    t_fortune_event *pevent[3];     /* pointers to events containing arc */
    double x, y;       /* position of vertex */
    double ymin, ymax; /* bounds on extremities of arc */
};

/* Voronoi cell vertex */
struct t_vvertex
{
    short int active;  /* 1 if vertex is active */ 
    double xc, yc;     /* coordinates */
    t_point *psite;    /* pointer to site that created vertex */
    t_voronoi_cell *pp1, *pp2, *pp3;   /* pointers to parent cells */
    t_fortune_event *pevent;    /* pointer to event that created vertex */
};

/* "half-edges" on boundary of Voronoi cell */
struct t_half_edge
{
    int edge;                   /* index of edge */
    t_vvertex *porigin, *pdestination;  /* pointers to extremities of edge */
    t_point *psite;             /* pointer to point in center of cell */
    struct t_half_edge *pprev, *pnext; /* pointers to previous and next half-edges */
};

/* Voronoi cell */
struct t_voronoi_cell
{
    short int active;  /* 1 if cell has at least one edge */
    t_point *psite;    /* pointer to point in center of cell */
    t_half_edge *pefirst, *pelast;  /* pointers to first and last edge */
    t_vvertex *pvfirst, *pvlast;  /* pointers to first and last vertex */
    short int nvertices; /* number of vertices */
    t_vvertex *pvertex[NMAXVPERCELL];    /* pointers to vertices */
    double r, g, b;      /* cell color */
};

