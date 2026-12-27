void print_event_queue(t_fortune_event event[NMAXEVENTS], t_fortune_event *pefirst)
/* print the queue of events for monitoring */
{
    int i, next;
    t_fortune_event *pevent; 
    
    pevent = pefirst;
//     next = event[first].next;
    printf("\nEvent queue: ");
    while (pevent != &event[0])
    {
        if (pevent->type) printf("(%i)-", pevent->event);
        else printf("%i-", pevent->event);
        pevent = pevent->pnext;
    }
    printf("\n"); 
}


void warn_event(int e)
{
    static int counter = 0;
    
    if ((e < 0)||(e > 10000))
    {
        printf("\n\n\n Warning #%i: detected anomalous arc %i\n\n\n", counter, e); 
        counter++;
        if (counter > 10) exit(1);
    }
}


void print_pbeachline(t_beachline beachline[NMAXEVENTS], t_beachline *pbfirst)
/* print the beachline for monitoring */
{
    t_beachline *arc;
    
    arc = pbfirst;
    while (arc != NULL)
    {
            printf("beachline[%i]: p = %i, x = %.3lg, y = %.3lg, events: [%i,%i,%i], interval = [%.3lg,%.3lg], prev = %i, next = %i\n", arc->arc, arc->psite->site, arc->x, arc->y, arc->pevent[0]->event, arc->pevent[1]->event, arc->pevent[2]->event, arc->ymin, arc->ymax, arc->pprev->arc, arc->pnext->arc); 
            
            warn_event(arc->pevent[0]->event);
            warn_event(arc->pevent[1]->event);
            warn_event(arc->pevent[2]->event);
            
            arc= arc->pnext;
    }
}

void print_active_vertices(t_vvertex vertex[NMAXVPOINTS], int nvertices)
/* print list of active vertices */
{
    int i;
    
    printf("Active vertices among %i: ", nvertices);
    for (i=0; i<nvertices; i++)
        if (vertex[i].active) printf("%i [%i,%i,%i]\n", vertex[i].pevent->event, vertex[i].pp1->psite->site, vertex[i].pp2->psite->site, vertex[i].pp3->psite->site);
    printf("\n"); 
}

void print_cell(t_voronoi_cell cell, t_half_edge edge[NMAXVPERCELL*NMAXVPOINTS], t_vvertex vertex[NMAXVPOINTS])
/* print parameters of Voronoi cell, for monitoring */
{
    int i, e, enext;
    t_half_edge *pe;
    
    printf("[print_cell] Voronoi cell %i:\n", cell.psite->site);
    printf("vertices: "); 
    for (i=0; i<cell.nvertices; i++)
        printf("%i, ", cell.pvertex[i]->psite->site);
    printf("\n");
    
//     printf("x coordinates: "); 
//     for (i=0; i<cell.nvertices; i++)
//         printf("%3lg, ", vertex[cell.vertex[i]].xc);
//     printf("\n");
    
    printf("vfirst = %i, vlast = %i\n", cell.pvfirst->psite->site, cell.pvlast->psite->site);
    printf("efirst = %i, elast = %i\n", cell.pefirst->edge, cell.pelast->edge);
    printf("boundary edges: %i -> ", cell.pefirst->edge);
//     e = cell.pefirst->edge;
//     enext = edge[e].next;
//     if (e != 0) while (enext != 0)
//     {
//         printf("%i -> ", enext);
//         enext = edge[enext].next;
//     }
    
    e = cell.pefirst->edge;
    pe = &edge[e];
//     e = pe->edge;
    while (pe != NULL)
    {
        e = pe->edge;
        printf("%i -> ", e);
        pe = edge[e].pnext;
     }
    
    printf("\n");
    
//     printf("list of edges: \n");
//     e = cell.efirst;
//     enext = edge[e].next;
//     if (e != 0) while (edge[e].next != 0)
//     {
//         printf("%i, [%i, %i]\n", e, edge[e].origin, edge[e].destination);
//         e = edge[e].next;
//     }
//     printf("\n");
    
    
//     printf("boundary vertices: %i ", cell.pvfirst->site);
//     e = cell.efirst;
//     while (edge[e].destination != 0)
//     {
//         printf(" -> %i", edge[e].pdestination->site);
//         e = edge[e].next;
//     }
//     printf("\n");
}

void print_edge(t_half_edge edge, int e)
/* print parameters of Voronoi cell, for monitoring */
{
    printf("edge %i:\n", e);
    printf("origin = %i, destination = %i\n", edge.porigin->psite->site, edge.pdestination->psite->site);
    printf("prev = %i, next = %i\n", edge.pprev->edge, edge.pnext->edge);
}

int point_in_triangle(t_point *x, t_vvertex *u, t_vvertex *v, t_vvertex *w)
/* returns 1 if point x is inside triangle with vertices u, v, w */
/* for error detection */
{
    double x1, x2, u1, u2, v1, v2, det, a, b;
    
    x1 = x->xc - w->xc;
    x2 = x->yc - w->yc;
    u1 = u->xc - w->xc;
    u2 = u->yc - w->yc;
    v1 = v->xc - w->xc;
    v2 = v->yc - w->yc;
    
    det = u1*v2 - u2*v1;
    if (det == 0.0) return(0);
    
    a = (v2*x1 - v1*x2)/det;
    b = (-u2*x1 + u1*x2)/det;
    
    return((a > 0)&&(b > 0)&&(a + b < 1));
}


int add_point(t_fortune_event event[NMAXEVENTS], t_point point[NMAXVPOINTS], int npoints, double x, double y)
/* add extra point (for boundaries) */
{
    event[npoints].type = 0;
    event[npoints].x = x;
    event[npoints].y = y;
    event[npoints].pp1 = &point[npoints]; 
    event[npoints].active = 1;
    
    return(npoints+1);
}

int init_event_queue(t_fortune_event event[NMAXEVENTS], t_point point[NMAXVPOINTS], int npoints)
/* initialize event queue with point events */
{
    int i;
    double omega;
    
    /* event 0 used as "buffer" point */
    event[0].type = -1;
    event[0].active = 0;
    event[0].pprev = &event[0];
    event[0].pnext = &event[0];
    
    #pragma omp parallel for private(i)
    for (i=1; i<npoints+1; i++)
    {
        event[i].type = 0;
        event[i].x = point[i].xc;
        event[i].y = point[i].yc;
        event[i].pp1 = &point[i];
        event[i].active = 1;
    }
        
    event[1].pprev = &event[0];
    event[1].pnext = &event[2];
    
    if (npoints > 0) event[npoints-1].pnext = &event[0];
    if (npoints > 1) event[npoints-1].pprev = &event[npoints-2];
    
    #pragma omp parallel for private(i)
    for (i=2; i<npoints-1; i++)
    {
        event[i].pprev = &event[i-1];
        event[i].pnext = &event[i+1];
    }
    
    #pragma omp parallel for private(i)
    for (i=0; i<npoints; i++)
    {
        event[i].parc1 = NULL;
        event[i].parc2 = NULL;
        event[i].parc3 = NULL;
    }
    
    #pragma omp parallel for private(i)
    for (i=npoints+1; i<NMAXEVENTS; i++)
        event[i].active = 0;
    
    /* for monitoring */
    #pragma omp parallel for private(i)
    for (i=0; i<NMAXEVENTS; i++)
        event[i].event = i;
    
    return(npoints);
}

t_fortune_event *pop_top_event(t_fortune_event **pefirst, t_fortune_event **pelast, t_fortune_event *null_event)
/* find event with smallest x and remove from queue */
/* returns pointer to event */
{
    int prev, next;
    short int type;
    double x;
    t_fortune_event *pevent, *ptop, *pprev, *pnext, *pfirst, *plast;
    
    /* find event with smallest x */
    x = 100.0*XMAX;
    ptop = *pefirst;
    pevent = *pefirst;
    while (pevent != null_event)
    {
        if ((pevent->x < x)&&(pevent->active))
        {
            x = pevent->x;
            ptop = pevent;
        }
        pevent = pevent->pnext;
    }
    pfirst = *pefirst;
    plast = *pelast;
    
    /* return data of popped event */
    type = ptop->type;
    
    /* remove event from queue */
    ptop->active = 0;
    if (ptop == *pefirst)
    {
        *pefirst = ptop->pnext;
        (*pefirst)->pprev = null_event;
    }
    else if (ptop == *pelast)
    {
        *pelast = ptop->pprev;
        (*pelast)->pnext = null_event;  
    }    
    else
    {
        pprev = ptop->pprev;
        pnext = ptop->pnext;
        pprev->pnext = ptop->pnext;
        pnext->pprev = ptop->pprev;
    }
    
    /* return pointer to top event */
    return(ptop);
}

int breakpoint(double x1, double x2, double y1, double y2, double xsw, double bpoint[2])
/* compute breakpoint between vertices (xi, yi) for sweepline position xsw */
/* returns the number of break points */
{
    double dx1, dx2, delta, r;
    double a, b, c, sign;
    
//     printf("Looking for breakpoints between (%.3lg, %.3lg) and (%.3lg, %.3lg)\n", x1, y1, x2, y2); 
    
    if (x1 == x2) 
    {
        bpoint[0] = 0.5*(y1 + y2);
        bpoint[1] = 0.5*(y1 + y2);
        return(1);
    }
        
    dx1 = x1 - xsw;
    dx2 = x2 - xsw;
    
    a = dx2 - dx1;
    b = dx2*y1 - dx1*y2;
    c = dx2*y1*y1 - dx1*y2*y2 + dx1*dx2*(dx1 - dx2);
    
    delta = b*b - a*c;
    
    /* return fake value if no intersection */
    if (delta < 0) 
    {
        bpoint[0] = -100.0;
        bpoint[1] = 100.0;
        return(0);
    }
    
    r = sqrt(delta);
        
    sign = a*(y2 - y1);
       
    if (a > 0.0)
    {
        bpoint[0] = (b-r)/a;
        bpoint[1] = (b+r)/a;
    }
    else
    {
        bpoint[0] = (b+r)/a;
        bpoint[1] = (b-r)/a;        
    }
    
    return(2);
}

double norm(double x, double y)
{
    return(sqrt(x*x+y*y));
}

double test_breakpoint(double x1, double x2, double y1, double y2, double xsw)
/* for test purposes only */
{
    double xc, yc, dx1, dx2, d1, d2, h;
    double xc1, xc2, bpoint[2];
    
    dx1 = x1 - xsw;
    dx2 = x2 - xsw;
    
    breakpoint(x1, x2, y1, y2, xsw, bpoint);
    yc = bpoint[0];
    xc = 0.5*(xsw + x1 + (yc-y1)*(yc-y1)/dx1); 
    
    d1 = norm(xc-x1, yc-y1);
    d2 = norm(xc-x2, yc-y2);
    h = xsw - xc;
    xc1 = 0.5*(xsw + x1 + (yc-y1)*(yc-y1)/dx1);
    xc2 = 0.5*(xsw + x2 + (yc-y2)*(yc-y2)/dx2);
    printf("xc1 = %.3lg, xc2 = %.3lg\n", xc1, xc2); 
    printf("xc = %.3lg, yc = %.3lg\n", xc, yc); 
    printf("d1 = %.3lg, d2 = %.3lg, h = %.3lg\n", d1, d2, h); 
}


double beachline_height(double y, t_beachline beachline[NMAXEVENTS], t_beachline *pbfirst, double sweepline_x)
/* find height of beachline at y */
{
    int i, imax;
    double x, xmax;
    t_beachline *arc;
    
    arc = pbfirst;
    xmax = 100.0*XMIN;
    /* find highest parabola */
    while (arc != NULL)
    {
        x = arc->x + (y - arc->y)*(y - arc->y)/(arc->x - sweepline_x);
        if (x > xmax)
        {
            xmax = x;
        }
        arc = arc->pnext;
    }
    
    return(0.5*(xmax + sweepline_x)); 
}


t_beachline *beachline_parc(double y, t_beachline beachline[NMAXEVENTS], t_beachline *pfirst, double sweepline_x)
/* find an insertion arc in beachline at y, returns pointer to arc */
{
    double x, xmax;
    t_beachline *arc, *arcmax;
    
    arc = pfirst;
    arcmax = arc;
    xmax = 100.0*XMIN;
    while (arc != NULL)
    {
        x = arc->x + (y - arc->y)*(y - arc->y)/(arc->x - sweepline_x);
        if (x > xmax)
        {
            xmax = x;
            arcmax = arc;
        }
        arc = arc->pnext;
    }
    
    return(arcmax); 
}

t_beachline* insert_arc_in_beachline(t_fortune_event *event, t_fortune_event *null_event, t_beachline beachline[NMAXEVENTS], int *beachline_length, double sweepline_x, t_beachline **pbfirst, t_beachline **pblast)
/* insert site event into beach line */
/* version without self-balancing search tree */
/* returns arc at inserted position */
{
    int k, b;
    double y, x, xmax, ybreak, large = 1000.0;
    t_beachline *parci, *parcj, *parcinext, *parcsecond;
    t_point *psite;
    
    /* 0 is default arc for empty beachline */
    
    if (*beachline_length == 1)
    {
        beachline[0].active = 0;
        beachline[0].pprev = &beachline[0];
        beachline[0].pnext = &beachline[0];
        beachline[0].psite = event->pp1;
        for (k=0; k<3; k++) beachline[0].pevent[k] = null_event;
        
        beachline[1].active = 1;
        beachline[1].x = event->x;
        beachline[1].y = event->y;
        beachline[1].psite = event->pp1;
        beachline[1].pprev = &beachline[0];
        beachline[1].pnext = &beachline[0];
        for (k=0; k<3; k++) beachline[1].pevent[k] = null_event;
        beachline[1].ymin = -large;
        beachline[1].ymax = large;
        beachline[1].pnext_same = NULL;
        
        *beachline_length = 2;
        *pbfirst = &beachline[1]; 
        *pblast = &beachline[1];
        return(&beachline[2]);
    }
    else if (*beachline_length < NMAXEVENTS)
    {
        y = event->y;

        /* find insert position */
        parci = *pbfirst;
        if (*beachline_length > 2)
        {
            psite = beachline_parc(y, beachline, *pbfirst, sweepline_x)->psite;
            
            y = event->y;
            parcj = *pbfirst;
            
            /* find first arc of correct site */
            while (parcj->psite != psite)
                parcj = parcj->pnext;
            ybreak = parcj->ymax;
            
            parcinext = parcj;
            while ((y > ybreak)&&(parcinext != &beachline[0]))
            {
                parcinext = parcj->pnext_same;
                parcj = parcinext;
                if (parcj != NULL) ybreak = parcj->ymax;
            }
            parci = parcj;
        }
        
        /* insert new arc in beachline */
        b = *beachline_length;
        
        beachline[b].psite = event->pp1;
        beachline[b].x = event->x;
        beachline[b].y = y;
        beachline[b].active = 1;
        beachline[b].ymin = parci->ymin;
        beachline[b].ymax = parci->ymax;
        beachline[b].pnext_same = &beachline[0];
        
        beachline[b+1].psite = parci->psite;
        beachline[b+1].x = parci->x;
        beachline[b+1].y = parci->y;
        beachline[b+1].active = 1;
        beachline[b+1].ymin = y;
        beachline[b+1].ymax = parci->ymax;
        beachline[b+1].pnext_same = parci->pnext_same;
        
        parci->ymax = y;
        parci->pnext_same = &beachline[b+1];
        
        if (parci == *pblast)
        {
            beachline[b].pprev = parci;
            parci->pnext = &beachline[b];
            beachline[b+1].pprev = &beachline[b];
            beachline[b].pnext = &beachline[b+1];
            beachline[b+1].pnext = NULL;
            
            *pblast = &beachline[b+1];
        }
        else if (parci == *pbfirst) 
        {
            parcsecond = parci->pnext;
            parci->pnext = &beachline[b];
            beachline[b].pprev = parci;
            beachline[b].pnext = &beachline[b+1];
            beachline[b+1].pprev = &beachline[b];
            beachline[b+1].pnext = parcsecond;
            parcsecond->pprev = &beachline[b+1];
        }
        else 
        {
            parcsecond = parci->pnext;
            beachline[b].pprev = parci;
            parci->pnext = &beachline[b];
            beachline[b].pnext = &beachline[b+1];
            beachline[b+1].pprev = &beachline[b];
            beachline[b+1].pnext = parcsecond;
            parcsecond->pprev = &beachline[b+1];
        }
        
        *beachline_length += 2;
        
        /* transfer associated events */
        beachline[b+1].pevent[0] = parci->pevent[0];
        parci->pevent[0] = null_event;
        parci->pevent[1] = null_event;
        beachline[b].pevent[2] = null_event; 
        beachline[b+1].pevent[1] = null_event;
        beachline[b+1].pevent[2] = null_event;
        
        return(&beachline[b]);
    }
    else return(&beachline[0]);
}

void remove_arc_from_beachline(t_beachline *parc, t_fortune_event *null_event)
/* remove one arc from beachline due to circle event */
{
    t_beachline *prev_arc, *next_arc;
    
//     printf("Removing arc %i from beachline\n", parc->site);
    
    parc->active = 0;
                   
    prev_arc = parc->pprev;
    next_arc = parc->pnext;
    prev_arc->pnext = next_arc;
    next_arc->pprev = prev_arc;
    
    parc->pprev = NULL;
    parc->pnext = NULL;
    
    /* remove event marks from beachline */
    prev_arc->pevent[0] = null_event;
    next_arc->pevent[2] = null_event;
       
    /* update ymin, ymax */
    if (parc->ymax > prev_arc->ymax) 
        prev_arc->ymax = parc->ymax;
    if (parc->ymin < next_arc->ymin) 
        next_arc->ymin = parc->ymin;
}


int compute_circumcircle_y(double x1, double y1, double x2, double y2, double x3, double y3, double *xc, double *yc, double *xr)
/* computes center and rightmost point of circumcircle through 3 points */
{
    double dx2, dy2, dx3, dy3, diff, dinv, r22, r32, r, x, y;
    
    dx2 = x2 - x1;
    dy2 = y2 - y1;
    dx3 = x3 - x1;
    dy3 = y3 - y1;
    diff = dx2*dy3 - dy2*dx3;
    if (diff == 0.0) return(0);     /* only happens if triangle degenerate */
    dinv = 0.5/diff;
    r22 = dx2*dx2 + dy2*dy2;
    r32 = dx3*dx3 + dy3*dy3;
    
    x = (dy3*r22 - dy2*r32)*dinv;
    y = (dx2*r32 - dx3*r22)*dinv;
    r = sqrt(x*x + y*y);
    *xc = x1 + x;
    *yc = y1 + y;
    *xr = *xc + r;
    return(1);
}

int check_circle_event(t_fortune_event event[NMAXEVENTS], int *nevents, t_fortune_event **pelast, t_beachline beachline[NMAXEVENTS], int beachline_length, double sweepline_x, t_beachline *insert_arc)
/* check for new circle event at inserted point */
/* returns 1 if new event found */
{
    int p1, p2, p3, n, next, nnext, t, shrink;
    double x1, y1, x2, y2, x3, y3, xc, yc, xr;
    t_beachline *next_arc, *nnext_arc;
    t_point *pp1, *pp2, *pp3;
    
//     printf("Checking for circle event at arc %i\n", insert); 
    
    if (insert_arc == &beachline[0]) return(0);
    if (insert_arc->arc > beachline_length - 1) return(0);

    next_arc = insert_arc->pnext;
    nnext_arc = next_arc->pnext;

    if (next_arc == NULL) return(0);
    if (nnext_arc == NULL) return(0);
        
    if (insert_arc->psite != nnext_arc->psite)
    {                
        pp1 = insert_arc->psite;
        pp2 = next_arc->psite;
        pp3 = nnext_arc->psite;
                        
        x1 = pp1->xc;
        x2 = pp2->xc;
        x3 = pp3->xc;
                
        y1 = pp1->yc;
        y2 = pp2->yc;
        y3 = pp3->yc;
        
        if (compute_circumcircle_y(x1, y1, x2, y2, x3, y3, &xc, &yc, &xr))
        {
            if ((xr > sweepline_x)) 
            {
                n = *nevents;
                if (n >= NMAXEVENTS) return(0);
            
                event[n].active = 1;
                event[n].pnext = &event[0];
                event[n].pprev = *pelast;
                (*pelast)->pnext = &event[n];
                event[n].type = 1;
                event[n].x = xr;
                event[n].y = yc;
                event[n].pp1 = pp1;
                event[n].pp2 = pp2;
                event[n].pp3 = pp3;
            
                event[n].xc = xc;
                event[n].yc = yc;
            
                /* associate arcs with new cicle event */                
                event[n].parc1 = insert_arc;
                event[n].parc2 = next_arc;
                event[n].parc3 = nnext_arc;
            
                *pelast = &event[n]; 
                
                /* associate new circle event with arcs */
                insert_arc->pevent[0] = &event[n];
                next_arc->pevent[1] = &event[n];
                nnext_arc->pevent[2] = &event[n];
                        
                return(1);
            }
        }
    }
    return(0);
}


int remove_event_from_queue(t_fortune_event *pevent, t_fortune_event *null_event, t_fortune_event *pefirst, t_fortune_event **pelast)
/* remove an unvalidated event from the event queue */
{
    t_fortune_event *pprev, *pnext;
    
    if ((pevent->type == 1)&&(pevent->active))
    {
//         printf("Removing event %i from queue\n", pevent->event);
        
        pevent->active = 0;
                           
        pprev = pevent->pprev;
        pnext = pevent->pnext;
        pprev->pnext = pnext;
        pnext->pprev = pprev;
        
        pevent->pprev = null_event;
        pevent->pnext = null_event;
                
        /* remove event marks */        
        pevent->parc1->pevent[0] = null_event;
        pevent->parc2->pevent[1] = null_event;
        pevent->parc3->pevent[2] = null_event;
        
        if (pevent == *pelast) *pelast = pprev;
        
//         print_event_queue(event, pefirst);
        
        return(1);
    }
    return(0);
}


void init_vcells(t_voronoi_cell vcell[NMAXVPOINTS], t_point point[NMAXVPOINTS], int nvpoints)
/* initialize voronoi cell data */
{
    int i;
    
    #pragma omp parallel for private(i)
    for (i=0; i<nvpoints+1; i++)
    {
        vcell[i].active = 0;
        vcell[i].psite = &point[i]; 
        vcell[i].pefirst = NULL;
        vcell[i].pelast = NULL;
        vcell[i].nvertices = 0; 
        vcell[i].r = 0.0;
        vcell[i].g = 0.5;
        vcell[i].b = 0.5;
    }
}



int add_vertex_to_cell(int vertex, t_vvertex *pvertex, t_voronoi_cell *cell)
/* add vertex to Voronoi cell */
/* returns 0 if cell has too many vertices */
{
//     printf("Adding vertex %i to cell %i (%i vertices)\n", vertex, cell->site, cell->nvertices); 
    if (cell->nvertices < NMAXVPERCELL) 
    {
        cell->pvertex[cell->nvertices] = pvertex;
        cell->nvertices++;
        return(1);
    }
    else 
    {
        printf("Too many vertices in Voronoi cell %i, try increasing NMAXVPERCELL\n", cell->psite->site);
        return(0);
    }
}

int add_pvertices_to_cell(t_voronoi_cell *pp1, t_voronoi_cell *pp2, t_voronoi_cell *pp3, t_vvertex vertex[NMAXVPOINTS], int nvertices, int nedges)
/* update Voronoi cell parent_cell, possibly adding a new edge */
{
    add_vertex_to_cell(nvertices, &vertex[nvertices], pp1);
    add_vertex_to_cell(nvertices, &vertex[nvertices], pp2);
    add_vertex_to_cell(nvertices, &vertex[nvertices], pp3);
            
    return(nedges);
}

void sort_vertices(t_voronoi_cell *cell, t_vvertex vertex[NMAXVPOINTS])
/* bubble sort vertices of cell by increasing x coordinate */
{
    int i, j, n, temp, v;
    double tempx, x[NMAXVPERCELL];
    t_vvertex *pv, *ptemp;
    
    n = cell->nvertices;
    for (i=0; i<n; i++) 
    {
        pv = cell->pvertex[i];
        x[i] = pv->xc;
    }
        
    /* bubble sort */
    for (i = 0; i < n - 1; i++) 
    {
        for (j = 0; j < n - i - 1; j++) 
        {
            if (x[j] > x[j+1]) 
            {
                tempx = x[j];
                x[j] = x[j+1];
                x[j+1] = tempx;
                                
                ptemp = cell->pvertex[j];
                cell->pvertex[j] = cell->pvertex[j+1];
                cell->pvertex[j+1] = ptemp;
            }
        }
    }
}


int build_vcell(t_voronoi_cell *cell, t_vvertex vertex[NMAXVPOINTS], t_half_edge edge[NMAXVPERCELL*NMAXVPOINTS], int nedges, short int *error2, short int *error3)
/* build a given cell */
{
    int v, e, p;
    double x1, x2, y1, y2, x, y, ymin, ymax;
    t_half_edge *pe;
    
    sort_vertices(cell, vertex);
        
    if (cell->nvertices < 2) return(nedges); 
    
    /* initialize with first edge */
    e = nedges;
        
    x1 = cell->pvertex[0]->xc;
    y1 = cell->pvertex[0]->yc;
    x2 = cell->pvertex[cell->nvertices-1]->xc;
    y2 = cell->pvertex[cell->nvertices-1]->yc;
        
    x = cell->pvertex[1]->xc;
    y = cell->pvertex[1]->yc;
    
    /* for error detection */
    ymin = y1;
    ymax = y1; 
    if (y2 < ymin) ymin = y2;
    else if (y2 > ymax) ymax = y2;
    if (y < ymin) ymin = y;
    else if (y > ymax) ymax = y;
    
    cell->active = 1;
    
    cell->pefirst = &edge[e];
    cell->pelast = &edge[e];
    if ((x2 - x1)*(y - y1) > (y2 - y1)*(x - x1))
    {
        cell->pvfirst = cell->pvertex[0];
        cell->pvlast = cell->pvertex[1];
        edge[e].porigin = cell->pvertex[0];
        edge[e].pdestination = cell->pvertex[1];
    }
    else
    {
        cell->pvfirst = cell->pvertex[1];
        cell->pvlast = cell->pvertex[0];
        edge[e].porigin = cell->pvertex[1];
        edge[e].pdestination = cell->pvertex[0];
    }
    edge[cell->pelast->edge].pnext = NULL;
    edge[e].pnext = NULL;
    edge[e].pprev = NULL;
    edge[e].edge = e;
    
    e++;
    
    for (v = 2; v < cell->nvertices; v++)
    {
        x = cell->pvertex[v]->xc;
        y = cell->pvertex[v]->yc;
    
        if (y < ymin) ymin = y;
        else if (y > ymax) ymax = y;
    
        if ((x2 - x1)*(y - y1) >= (y2 - y1)*(x - x1))
        {
            /* add edge to the right */
            edge[e].pprev = cell->pelast;
            edge[e].porigin = cell->pvlast;
            edge[e].pdestination = cell->pvertex[v];
            edge[e].pnext = NULL;
            
            cell->pelast->pnext = &edge[e];
            
            cell->pelast = &edge[e];
            cell->pvlast = cell->pvertex[v];
            
            cell->pelast->pnext = NULL;
        }
        else
        {
            /* add edge to the left */
            edge[e].pprev = NULL;
            edge[e].pnext = cell->pefirst;
            edge[e].porigin = cell->pvertex[v];
            edge[e].pdestination = cell->pvfirst;
            
            cell->pefirst->pprev = &edge[e];
            
            cell->pefirst = &edge[e];
            cell->pvfirst = cell->pvertex[v];
        }
        edge[e].psite = cell->psite;
        edge[e].edge = e;
        e++;
    }
    /* close cell */
    cell->pelast->pnext = &edge[e];
    edge[e].porigin = cell->pvlast;
    edge[e].pdestination = cell->pvfirst;
    edge[e].edge = e;
    edge[e].pnext = NULL;
    edge[e].pprev = cell->pelast;
    e++;
        
    /* rebuild vertices in correct order */
    pe = cell->pefirst;
    e = pe->edge;
    cell->pvertex[0] = pe->porigin;
    v = 0;
    while (pe != NULL)
    {
        cell->pvertex[v] = pe->pdestination;
        e = pe->edge;
        pe = edge[e].pnext;
        v++;
    }
    *error2 = ((cell->nvertices <= 2)&&(cell->psite->site < ncircles)); 
//     *error3 = ((cell->nvertices == 3)&&(cell->psite->site < ncircles)); 
    
    if ((cell->nvertices == 3)&&(cell->psite->site < ncircles))
    {
        p = point_in_triangle(cell->psite, cell->pvertex[0], cell->pvertex[1], cell->pvertex[2]);
        *error3 = 1 - p;
    }
    else *error3 = 0;
    
    
    return(nedges + cell->nvertices);
}

int build_voronoi_cells(t_vvertex vertex[NMAXVPOINTS], t_half_edge edge[NMAXVPERCELL*NMAXVPOINTS], t_voronoi_cell vcell[NMAXVPOINTS], int nvpoints, short int *error)
/* build the cells */
{
    int i, nv, nedges = 1, nerrors2 = 0, nerrors3 = 0; 
    short int newerror2, newerror3;
    
//     printf("Building Voronoi cells\n");
    *error = 0;
    for (i=0; i<nvpoints; i++)
    {
        nedges = build_vcell(&vcell[i], vertex, edge, nedges, &newerror2, &newerror3);
        if (newerror2) 
        {
            nerrors2++;
//             printf("error detected: cell %i had %i vertices\n", i, vcell[i].nvertices);
        }
        if (newerror3) 
        {
            nerrors3++;
//             printf("error detected: cell %i had %i vertices\n", i, vcell[i].nvertices);
        }
        if ((nerrors2 >= VORONOI_ERRORA_NMIN)||(nerrors3 >= VORONOI_ERRORB_NMIN)) 
        {
            *error = 1;
//             printf("%i errors of type 2, %i errors of type 3 detected\n", nerrors2, nerrors3); 
        }
    }
    return(nedges); 
}


int build_voronoi(t_point point[NMAXVPOINTS], int nvpoints, t_vvertex vertex[NMAXVPOINTS], t_voronoi_cell vcell[NMAXVPOINTS], t_half_edge edge[NMAXVPERCELL*NMAXVPOINTS], short int *error)
/* build Voronoi cells */
{
    int i, k, nevents, nactive, beachline_length = 1, removed_event, nvertices, nedges;
    short int shrink;
    double sweepline_x;
    t_fortune_event *event, *pefirst, *pelast, *petop; 
    t_beachline *beachline, *pprev_arc, *prev_arc, *next_arc, *insert_arc, *parc1, *parc2, *parc3, *pbfirst, *pblast, *pleft_arc, *pright_arc, *premoved_arc;  
    char message[50];
    
    event = (t_fortune_event *)malloc(NMAXEVENTS*sizeof(t_fortune_event)); 
    beachline = (t_beachline *)malloc(NMAXEVENTS*sizeof(t_beachline)); 
        
    nvertices = 0;
    nedges = 0;
    sweepline_x = 10.0*XMIN;
 
    /* initialise event queue */
    nevents = init_event_queue(event, point, nvpoints);
    
//     printf("[build_voronoi] Found %i events\n", nevents); 
    
    #pragma omp parallel for private(i)
    for (i=0; i<NMAXEVENTS; i++)
    {
        beachline[i].arc = i;
        beachline[i].pprev = &beachline[0];
        beachline[i].pnext = &beachline[0];
        for (k=0; k<2; k++) beachline[i].pevent[k] = &event[0];
    }
    
    beachline_length = 1;
    nactive = nevents;
    pbfirst = &beachline[1];
    pefirst = &event[1];
    pelast = &event[nevents-1]; 
        
    /* initialise Voronoi cells */
    init_vcells(vcell, point, nvpoints);
    
    while (nactive > 0)
    {        
        /* pop top event */
        petop = pop_top_event(&pefirst, &pelast, &event[0]);

        if (petop->type == 0)     /* case of site event */
        {
            sweepline_x = petop->x;
            nactive--;

            insert_arc = insert_arc_in_beachline(petop, &event[0], beachline, &beachline_length, sweepline_x, &pbfirst, &pblast);
            
//             print_event_queue(event, pefirst);
            
            prev_arc = insert_arc->pprev;            
            pprev_arc = prev_arc->pprev;
            
//             print_pbeachline(beachline, pbfirst);
    
            if (check_circle_event(event, &nevents, &pelast, beachline, beachline_length, sweepline_x, pprev_arc))
            {
                nactive++;
                nevents++;
            }
            
            if (check_circle_event(event, &nevents, &pelast, beachline, beachline_length, sweepline_x, prev_arc))
            {
                nactive++;
                nevents++;
            }
            
            if (check_circle_event(event, &nevents, &pelast, beachline, beachline_length, sweepline_x, insert_arc))
            {
                nactive++;
                nevents++;
            }
            
        }
        else    /* case of circle event */
        {
            sweepline_x = petop->x;
            nactive--;

            parc1 = petop->parc1;
            parc2 = petop->parc2;
            parc3 = petop->parc3;
                                                        
            pleft_arc = beachline_parc(petop->yc - VORONOI_SMALL, beachline, pbfirst, sweepline_x);
            pright_arc = beachline_parc(petop->yc + VORONOI_SMALL, beachline, pbfirst, sweepline_x);
                         
            shrink = ((parc1 != NULL)&&(parc3 != NULL));
            if (shrink) 
                shrink = ((pleft_arc->psite == parc1->psite)&&(pright_arc->psite == parc3->psite));

            if (shrink)
            {
                /* add Voronoi vertex */
                vertex[nvertices].xc = petop->xc;
                vertex[nvertices].yc = petop->yc;
                vertex[nvertices].pp1 = &vcell[petop->pp1->site];
                vertex[nvertices].pp2 = &vcell[petop->pp2->site];
                vertex[nvertices].pp3 = &vcell[petop->pp3->site];
                vertex[nvertices].pevent = petop;
                vertex[nvertices].active = 1; 
                petop->pvertex = &vertex[nvertices]; 
                
                /* create edges and Voronoi cells */
                nedges = add_pvertices_to_cell(vertex[nvertices].pp1, vertex[nvertices].pp2, vertex[nvertices].pp3, vertex, nvertices, nedges);
                nvertices++;

                /* find adjacent arcs for circle event check */
                premoved_arc = petop->parc2;
                prev_arc = premoved_arc->pprev;
                next_arc = premoved_arc->pnext;
                pprev_arc = prev_arc->pprev;
            
                /* remove arc from beachline */
                remove_arc_from_beachline(premoved_arc, &event[0]);
                                
                /* remove invalidated events from queue */
                for (k=0; k<3; k++)
                {
                    removed_event = premoved_arc->pevent[k]->event;
                    if ((removed_event < NMAXEVENTS)&&(removed_event >= 0))
                        nactive -= remove_event_from_queue(premoved_arc->pevent[k], &event[0], pefirst, &pelast); 
                }    
                
                /* check for new circle events */
                if (prev_arc != NULL)
                {
                    if (check_circle_event(event, &nevents, &pelast, beachline, beachline_length, sweepline_x, prev_arc))
                    {
                        nactive++;
                        nevents++;
                    }
                }
                if (pprev_arc != NULL)
                {
                    if (check_circle_event(event, &nevents, &pelast, beachline, beachline_length, sweepline_x, pprev_arc))
                    {
                        nactive++;
                        nevents++;
                    }
                }
            }
             
        }
    }
//     print_event_queue(event, pefirst);
        
    nedges = build_voronoi_cells(vertex, edge, vcell, nvpoints, error);
//     printf("error = %i\n", *error);
    
    free(event);
    free(beachline); 
    
    return(nvertices); 
}
