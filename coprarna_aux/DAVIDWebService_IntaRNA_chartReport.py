#!/usr/bin/env python
# fork: DAVID-WS moved from david-d.ncifcrf.gov to davidbioinformatics.nih.gov
# (March 2024; see https://doi.org/10.1093/nar/gkag470). The user's registered
# DAVID email is passed as argv[3] (never hardcoded; --david-email of
# CopraRNA2.pl). Usage: DAVIDWebService_IntaRNA_chartReport.py <table_csv> <top_n> <email>

import sys
import socket
# fail fast instead of hanging on an unreachable/unresponsive DAVID endpoint
socket.setdefaulttimeout(60)

IntaRNA_result = sys.argv[1]
enrich_count = int(sys.argv[2])
# registered DAVID email for the web service (authenticate)
david_email = sys.argv[3] if len(sys.argv) > 3 else ""
if not david_email:
    print("DAVID enrichment failed: no email given (use --david-email)",
          file=sys.stderr)
    sys.exit(1)
#print IntaRNA_result

with open(IntaRNA_result) as file:
    IntaRNA_lines = file.readlines()

#print IntaRNA_lines[1]

backgroundList = []
# go through IntaRNA output line by line and extract Entrez Gene Ids
for i in range(1,len(IntaRNA_lines)): # range omits the right boundary
    # split
    curr_line = IntaRNA_lines[i]
    split = curr_line.split(";")
    entrezID = split[37] ## edit 2.0.5.1 // changed to 37 because of new IntaRNA output
    backgroundList.append(entrezID)

backgroundList = list(map(str,backgroundList))

print ("background:" + str(len(backgroundList)))

inputList = backgroundList[0:enrich_count]
print ("input:" + str(len(inputList)))

inputIds = ",".join(inputList)
#print inputIds
backgroundIds = ",".join(backgroundList)
#print backgroundIds

#sys.exit()

sys.path.append('../')

import logging
import traceback as tb
import suds.metrics as metrics
from suds import *
from suds.client import Client
from datetime import datetime

errors = 0
#setup_logging()

#logging.getLogger('suds.client').setLevel(logging.DEBUG)

url = 'https://davidbioinformatics.nih.gov/webservice/services/DAVIDWebService?wsdl'
print ('url=%s' % url)
try:
    # create a service client using the wsdl.
    client = Client(url)
    ws = 'https://davidbioinformatics.nih.gov/webservice/services/DAVIDWebService.DAVIDWebServiceHttpSoap11Endpoint/'
    client.wsdl.services[0].setlocation(ws)

    #
    # print the service (introspection)
    #
    print (client)

    #authenticate user email
    auth = client.service.authenticate(david_email)
    print (auth)
    if auth is None or "fail" in str(auth).lower():
        # fork: fail cleanly so the pipeline can skip the DAVID enrichment.
        # Self-service registration: https://davidbioinformatics.nih.gov/
        # webservice/register.htm (organizational email address).
        print ("DAVID enrichment failed: the email '%s' is not registered with "
              "the DAVID web service. Register at "
              "https://davidbioinformatics.nih.gov/webservice/register.htm and "
              "pass the registered email with --david-email; continuing without "
              "DAVID enrichment." % david_email, file=sys.stderr)
        sys.exit(1)

    # add enrich_count (amount) predicted
    idType = 'ENTREZ_GENE_ID'
    listName = 'make_up'
    listType = 0
    print (client.service.addList(inputIds, idType, listName, listType))

    print (client.service.getDefaultCategoryNames())

    thd = 1
    ct = 1
    print (client.service.getChartReport(thd,ct))
except Exception as e:
    # DAVID webservice unreachable/dead: report cleanly, signal failure to the
    # CopraRNA pipeline (it then skips the aux enrichment table)
    print ("DAVID enrichment failed: %s" % e, file=sys.stderr)
    sys.exit(1)

