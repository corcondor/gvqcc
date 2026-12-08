// Immutable, compressed backing for the large arrays read by native KickMix.
// The hook is enabled only around Circuit.from_file. All gate execution and
// validation stay inside the installed native library. Linux/glibc, x86-64.
#define _GNU_SOURCE
#include <dlfcn.h>
#include <errno.h>
#include <fcntl.h>
#include <signal.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <sys/mman.h>
#include <unistd.h>

extern void *__libc_memalign(size_t, size_t);
extern void __libc_free(void *);
#ifdef GVQ_USE_ZSTD
extern size_t ZSTD_compressBound(size_t);
extern size_t ZSTD_compress(void *,size_t,const void *,size_t,int);
extern size_t ZSTD_decompress(void *,size_t,const void *,size_t);
extern unsigned ZSTD_isError(size_t);
static int LZ4_compressBound(int n){return (int)ZSTD_compressBound(n);}
static int LZ4_compress_default(const char *p,char *q,int n,int cap){size_t v=ZSTD_compress(q,cap,p,n,3);return ZSTD_isError(v)?0:(int)v;}
static int LZ4_decompress_safe(const char *p,char *q,int n,int cap){size_t v=ZSTD_decompress(q,cap,p,n);return ZSTD_isError(v)?-1:(int)v;}
#else
extern int LZ4_compressBound(int);
extern int LZ4_compress_default(const char *,char *,int,int);
extern int LZ4_decompress_safe(const char *,char *,int,int);
#endif

enum { PAGE_CHUNK=524288, MAX_ARRAYS=32 };
struct block { off_t offset; int length, raw; };
static int handle=-1, index_handle=-1;
static uint32_t array_capacity=0,array_index=0;
static void take_index(void *dst,size_t n) {
    if(read(index_handle,dst,n)!=(ssize_t)n)abort();
}
static char packed[PAGE_CHUNK+8192];
struct array {
    char *start;
    size_t reserved, data_size;
    struct block *blocks;
    int count, window;
};
static struct array arrays[MAX_ARRAYS];
static int enabled, initialized;
static size_t compressed_bytes, raw_bytes;
static struct sigaction original_segv;
static size_t (*real_read)(void *,size_t,size_t,FILE *);
static size_t (*real_write)(const void *,size_t,size_t,FILE *);

static void unmap_window(struct array *a) {
    if(a->window<0)return;
    void *addr=a->start+(size_t)a->window*PAGE_CHUNK;
    if (mprotect(addr,PAGE_CHUNK,PROT_NONE)!=0 || madvise(addr,PAGE_CHUNK,MADV_DONTNEED)!=0)_exit(187);
    a->window=-1;
}
static void load_window(struct array *a,int idx) {
    if (a->window==idx) return;
    if(idx<0 || idx>=a->count || !a->blocks[idx].length)_exit(188);
    unmap_window(a);
    char *dst=a->start+(size_t)idx*PAGE_CHUNK;
    struct block *b=a->blocks+idx;
    if(mprotect(dst,PAGE_CHUNK,PROT_READ|PROT_WRITE)!=0)_exit(189);
    if(pread(handle,packed,b->length,b->offset)!=b->length)_exit(192);
    if(LZ4_decompress_safe(packed,dst,b->length,b->raw)!=b->raw)_exit(190);
    if(mprotect(dst,PAGE_CHUNK,PROT_READ)!=0)_exit(191);
    a->window=idx;
}
static void fault(int signum,siginfo_t *info,void *ctx) {
    uintptr_t addr=(uintptr_t)info->si_addr;
    for(int i=0;i<MAX_ARRAYS;i++){
        struct array *a=arrays+i;
        size_t offset=addr-(uintptr_t)a->start;
        if(!a->start || offset>=a->data_size)continue;
        const int idx=(int)(offset/PAGE_CHUNK);
        if(a->window==idx)break;  // A write fault on an immutable array is a real failure.
        load_window(a,idx);
        return;
    }
    sigaction(signum,&original_segv,NULL);
    if(original_segv.sa_flags & SA_SIGINFO) {
        if(original_segv.sa_sigaction)original_segv.sa_sigaction(signum,info,ctx);
    } else if(original_segv.sa_handler!=SIG_DFL && original_segv.sa_handler!=SIG_IGN) {
        original_segv.sa_handler(signum);
    }
}
void begin_native_read(void) {
    if(!initialized){
        real_read=dlsym(RTLD_NEXT,"fread");
        real_write=dlsym(RTLD_NEXT,"fwrite");
        if(!real_read || !real_write)abort();
        struct sigaction sa={0};sa.sa_sigaction=fault;sa.sa_flags=SA_SIGINFO;
        sigemptyset(&sa.sa_mask);
        if(sigaction(SIGSEGV,&sa,&original_segv)!=0)abort();
        handle=open(getenv("GVQ_INDEXED_TAPE"),O_RDONLY);
        index_handle=open(getenv("GVQ_NATIVE_INDEX"),O_RDONLY);
        if(handle<0 || index_handle<0)abort();
        take_index(&array_capacity,sizeof(array_capacity));
        initialized=1;
    }
    enabled=1;
}
uint64_t end_native_read(void){enabled=0;if(array_index!=array_capacity)abort();return compressed_bytes;}
uint64_t native_raw_bytes(void){return raw_bytes;}
void *aligned_alloc(size_t align,size_t n){
    if(!enabled || n<PAGE_CHUNK || align>4096)return __libc_memalign(align,n);
    size_t size=(n+PAGE_CHUNK-1)/PAGE_CHUNK*PAGE_CHUNK;
    for(int i=0;i<MAX_ARRAYS;i++){
        struct array *a=arrays+i;
        if(a->start)continue;
        void *ptr=mmap(NULL,size,PROT_NONE,MAP_PRIVATE|MAP_ANONYMOUS,-1,0);
        if(ptr==MAP_FAILED)return NULL;
        a->reserved=size;a->data_size=0;a->window=-1;
        a->count=(int)(size/PAGE_CHUNK);a->blocks=calloc(a->count,sizeof(struct block));
        if(!a->blocks){munmap(ptr,size);return NULL;}
        a->start=ptr;
        return ptr;
    }
    return __libc_memalign(align,n);
}
void free(void *ptr){
    if(!ptr)return;
    if(initialized)for(int i=0;i<MAX_ARRAYS;i++){
        struct array *a=arrays+i;
        if(a->start!=ptr)continue;
        a->start=NULL;

        __libc_free(a->blocks);
        munmap(ptr,a->reserved);
        memset(a,0,sizeof *a);
        return;
    }
    __libc_free(ptr);
}
size_t fread(void *ptr,size_t s,size_t n,FILE *f) {
    if(!real_read)real_read=dlsym(RTLD_NEXT,"fread");
    if(enabled && s && n)for(int i=0;i<MAX_ARRAYS;i++){
        struct array *a=arrays+i;
        if(a->start!=ptr)continue;
        size_t bytes=s*n;
        if(bytes/s!=n || bytes>a->reserved || a->data_size)abort();
        uint64_t indexed_size;
        uint32_t count;
        take_index(&indexed_size,8);take_index(&count,4);
        if(indexed_size!=bytes || count!=(bytes+PAGE_CHUNK-1)/PAGE_CHUNK || array_index++>=array_capacity)abort();
        char *scratch=malloc(PAGE_CHUNK), *check=malloc(PAGE_CHUNK);
        if(!scratch||!check)abort();
        a->data_size=bytes;
        for(uint32_t j=0;j<count;j++) {
            struct block *b=&a->blocks[j];
            uint64_t offset;uint32_t size,part;
            take_index(&offset,8);take_index(&size,4);take_index(&part,4);
            if(size>sizeof(packed) || part>PAGE_CHUNK || !part)abort();
            b->offset=offset;b->length=size;b->raw=part;
            if(real_read(scratch,1,part,f)!=part || pread(handle,packed,size,offset)!=(ssize_t)size)abort();
            if(LZ4_decompress_safe(packed,check,size,part)!=(int)part || memcmp(scratch,check,part))abort();
            compressed_bytes+=size;
        }
        raw_bytes+=bytes;
        free(scratch);free(check);
        return n;
    }
    return real_read(ptr,s,n,f);
}
size_t fwrite(const void *ptr,size_t s,size_t n,FILE *f){
    if(!real_write)real_write=dlsym(RTLD_NEXT,"fwrite");
    if(initialized && s && n)for(int i=0;i<MAX_ARRAYS;i++){
        struct array *a=arrays+i;
        size_t offset=(uintptr_t)ptr-(uintptr_t)a->start;
        if(!a->start || offset>=a->data_size)continue;
        size_t bytes=s*n;
        if(bytes/s!=n || bytes>a->data_size-offset)abort();
        size_t written=0;
        while(written<bytes){
            int idx=(int)(offset/PAGE_CHUNK);
            size_t count=PAGE_CHUNK-offset%PAGE_CHUNK;
            if(count>bytes-written)count=bytes-written;
            load_window(a,idx);
            size_t k=real_write(a->start+offset,1,count,f);
            written+=k;
            if(k!=count)break;
            offset+=count;
        }
        return written/s;
    }
    return real_write(ptr,s,n,f);
}
