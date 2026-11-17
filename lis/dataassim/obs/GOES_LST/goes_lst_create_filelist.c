//-----------------------BEGIN NOTICE -- DO NOT EDIT-----------------------
// NASA Goddard Space Flight Center
// Land Information System Framework (LISF)
// Version 7.5
//
// Copyright (c) 2024 United States Government as represented by the
// Administrator of the National Aeronautics and Space Administration.
// All Rights Reserved.
//-------------------------END NOTICE -- DO NOT EDIT-----------------------

/* Standard C headers */
#include <stdio.h>

/* POSIX header */
#include <glob.h>

/* Name mangling macro header */
#include "ftn.h"

/* Function prototypes */
int FTN(goes_lst_create_filelist) (const char *pattern,
                                   const char *filelist_name);
//BOP
//
// !ROUTINE: goes_lst_create_filelist
// \label{goes_lst_create_filelist}
//
// !REVISION HISTORY:
//  17 Nov 2026: Copy of SMAP_NRTsm/create_filelist.c (Eric Kemp) with a
//               distinct symbol name, so that the GOES LST reader does not
//               depend on the SMAP NRT reader being compiled.
//
// !INTERFACE:
int FTN(goes_lst_create_filelist) (const char *pattern,
                                   const char *filelist_name)

// !DESCRIPTION:
//  Searches for files matching a glob pattern and writes their names
//  (sorted, one per line) to a text file. An empty file is written if no
//  file matches. Returns 0 on success, 1 on a glob error.
//EOP

{
    glob_t globbuf;
    FILE * outfile = NULL;
    int ierr;
    int rc;
    size_t i;

    rc = 0;
    globbuf.gl_offs = 0;
    ierr = glob(pattern, 0, NULL, &globbuf);

    outfile = fopen(filelist_name,"w");
    if (outfile == NULL) {
        globfree(&globbuf);
        return 1;
    }
    if (ierr == 0) {
        for (i = 0; i < globbuf.gl_pathc; i++) {
            fprintf(outfile,"%s\n", globbuf.gl_pathv[i]);
        }
    } else if (ierr != GLOB_NOMATCH) {
        rc = 1;
    }
    fclose(outfile);

    globfree(&globbuf);
    return rc;
}
