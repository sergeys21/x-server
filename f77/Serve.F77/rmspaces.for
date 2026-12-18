c --------------------------------------------------
c Subroutine to remove all spaces from a string
c str:    input/output character string
c outlen: length of the string without spaces
c --------------------------------------------------
        Subroutine rmspaces(str, outlen)
        Character*(*) str
        Integer outlen, i, inlen

        inlen = len(str)
        outlen = 0
        if (inlen .eq. 0) return

        do i=1,inlen  !==========================+
           if (str(i:i) .ne. ' ') then !------+  |
              outlen = outlen + 1            !|  |
              str(outlen:outlen) = str(i:i)  !|  |
           endif !----------------------------+  |
        enddo !==================================+

c Fill the remaining characters with trailing blanks
        if (outlen .lt. inlen) then !--+
           str(outlen+1:inlen) = ' '  !|
        endif  !-----------------------+

        return
        end
