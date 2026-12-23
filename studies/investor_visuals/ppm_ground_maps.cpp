// Redraw the two figures on the same survey grid from the archived ground survey.
// From the repository root, with Cairo and pkg-config installed:
// c++ -std=c++17 -O2 studies/investor_visuals/ppm_ground_maps.cpp $(pkg-config --cflags --libs cairo) -o /tmp/ppm-charts
// /tmp/ppm-charts docs/assets docs/assets
#include <cairo.h>
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <stdexcept>
#include <string>

using std::string;
struct RGB { double r, g, b; };
RGB unpack(unsigned c) { return {double(c>>16&255), double(c>>8&255), double(c&255)}; }
unsigned pack(RGB c) {
    auto byte=[](double v){return unsigned(std::clamp(std::round(v),0.,255.));};
    return 0xff000000u | (byte(c.r)<<16) | (byte(c.g)<<8) | byte(c.b);
}
RGB mix(RGB a, RGB b, double t) {
    return {a.r+t*(b.r-a.r),a.g+t*(b.g-a.g),a.b+t*(b.b-a.b)};
}
// A single slate ramp. Use the same transfer function for the graphic and
// legend. This is a visual restyling only. No heights are taken from the image.
unsigned ink(unsigned pixel) {
    const RGB p=unpack(pixel);
    const double v=.28*p.r+.60*p.g+.12*p.b;
    const double chroma=p.r-p.b-.054*v;
    const double range=std::max({p.r,p.g,p.b})-std::min({p.r,p.g,p.b});
    if (range<12 && (v<30 || v>249)) return pixel;
    const double side=std::clamp(chroma/24.,-1.,1.);
    const double q=.5+.5*side*std::clamp((241.-v)/202.,0.,1.);
    const auto c = mix(unpack(0x182e45),unpack(0xe8f1f7),q);
    return pack(c);
}

void check(cairo_status_t code) {
    if (code!=CAIRO_STATUS_SUCCESS) throw std::runtime_error(cairo_status_to_string(code));
}
void colour(cairo_t *p, unsigned c) {
    auto rgb=unpack(c);
    cairo_set_source_rgb(p,rgb.r/255.,rgb.g/255.,rgb.b/255.);
}
void text(cairo_t *p,double x,double y,const string& str,double size,unsigned col=0xcad3dc,
          double angle=0) {
    cairo_save(p);
    cairo_translate(p,x,y);
    cairo_rotate(p,angle);
    cairo_select_font_face(p,"Helvetica",CAIRO_FONT_SLANT_NORMAL,CAIRO_FONT_WEIGHT_NORMAL);
    cairo_set_font_size(p,size);
    cairo_text_extents_t ex;
    cairo_text_extents(p,str.c_str(),&ex);
    colour(p,col);
    cairo_move_to(p,-ex.width/2-ex.x_bearing,-ex.height/2-ex.y_bearing);
    cairo_show_text(p,str.c_str());
    cairo_restore(p);
}
void line(cairo_t *p,double x,double y,double u,double v) {
    colour(p,0x8997a7);
    cairo_set_line_width(p,1.35);
    cairo_move_to(p,x,y); cairo_line_to(p,u,v); cairo_stroke(p);
}
void tile(cairo_t *p, cairo_surface_t *src, int sx, int sy, int sw, int sh,
          double x,double y,double w,double h) {
    cairo_surface_flush(src);
    auto bytes=cairo_image_surface_get_data(src);
    int stride=cairo_image_surface_get_stride(src);
    for (int j=sy;j<sy+sh;++j) {
        auto row=reinterpret_cast<uint32_t *>(bytes+j*stride);
        for(int i=sx;i<sx+sw;++i) row[i]=ink(row[i]);
    }
    cairo_surface_mark_dirty_rectangle(src,sx,sy,sw,sh);
    cairo_save(p);
    cairo_translate(p,x,y); cairo_scale(p,w/sw,h/sh);
    cairo_rectangle(p,0,0,sw,sh); cairo_clip(p);
    cairo_set_source_surface(p,src,-sx,-sy);
    cairo_pattern_set_filter(cairo_get_source(p),CAIRO_FILTER_BEST);
    cairo_paint(p);
    cairo_restore(p);
}

void plot(string input, string output, bool residual, int scale) {
    string name=residual ? "ppm-ground-residual-source.png" : "ppm-ground-map.png";
    auto src=cairo_image_surface_create_from_png((input+"/"+name).c_str());
    check(cairo_surface_status(src));
    if (cairo_image_surface_get_width(src)!=(residual?5684:5833) ||
        cairo_image_surface_get_height(src)!=3260)
        throw std::runtime_error("Unexpected source chart dimensions");
    auto canvas=cairo_image_surface_create(CAIRO_FORMAT_RGB24,1200*scale,694*scale);
    auto p=cairo_create(canvas);
    cairo_scale(p,scale,scale);
    colour(p,0x0d1117); cairo_paint(p);
    // Both plots share the same pixel limits and station axes in the originals.
    constexpr double left=85, top=24, width=955, height=width*2662/4563, base=top+height;
    tile(p,src,418,134,4563,2662,left,top,width,height);
    const int xs[]={687,1134,1581,2029,2476,2924,3371,3818,4266,4713};
    const int ys[]={2527,2080,1633,1074,402};
    for(int j=0;j<10;++j) {
        double x=left+(xs[j]+.5-418)*width/4563;
        line(p,x,base,x,base+8);
        text(p,x,base+30,std::to_string(j+1),23);
    }
    for(int j=0;j<5;++j) {
        double y=top+(ys[j]+.5-134)*height/2662;
        line(p,left-8,y,left,y);
        text(p,left-27,y,std::to_string(j+1),23);
    }
    text(p,22,top+height/2,"Row",24,0xe6edf3,-std::acos(-1.)/2);
    text(p,left+width/2,base+75,"Station along the row",24,0xe6edf3);
    constexpr double bx=1072, bw=22, by=top+62, bh=height-62;
    tile(p,src,5122,400,99,2130,bx,by,bw,bh);
    text(p,1120,top+21,residual?"ΔB (nT)":"B (nT)",24,0xe6edf3);
    // Retain the exact tick locations of the figure, including the zero.
    const int change[]={552,1009,1465,1921,2378};
    const int total[]={510,878,1245,1612,1979,2346};
    for(int i=0;i<(residual?5:6);++i) {
        int index=(residual?change:total)[i];
        double y=by+(index+.5-400)*bh/2130;
        line(p,bx+bw,y,bx+bw+6,y);
        auto label = residual ? std::to_string(std::abs(6-3*i)) : std::to_string(41920-10*i);
        if (residual && i!=2) label=(i<2?"+":"−")+label;
        text(p,bx+bw+(residual?36:49),y,label,22);
    }
    check(cairo_status(p));
    string out=output+(residual?"/ppm-ground-residual.png":"/ppm-ground-total.png");
    check(cairo_surface_write_to_png(canvas,out.c_str()));
    cairo_destroy(p); cairo_surface_destroy(canvas); cairo_surface_destroy(src);
}
int main(int argc,char** argv) {
    if(argc!=3 && argc!=4) return 1;
    const int scale=argc==4 ? std::stoi(argv[3]) : 2;
    if(scale<1 || scale>4) return 1;
    for(bool residual:{true,false}) plot(argv[1],argv[2],residual,scale);
}
